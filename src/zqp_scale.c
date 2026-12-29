/* zqp_scale.c: what zuqp does about DAQP's proximal path, where a singular
 * H or an LP is solved by proximal-point iterations (D23 and zuqp#31; D18 as
 * amended and zuqp#35).
 *
 * DAQP stops its proximal iterations at a fixed point: max|x - x_old| <=
 * eta * eps for an LP (daqp_prox.c:211), with eta at most 1e-6 unless max|f|
 * is above 1e4. A step moves x by about eps * |f|, so when the costs are
 * small the first steps look converged, and DAQP reports a point that is not
 * optimal with exit flag 1. Two remedies, both outside DAQP, which stays
 * unpatched (D19):
 *
 * - An LP whose costs are all below 1 in size is scaled by a power of two,
 *   so that DAQP solves one whose largest cost is in [1, 2). The solution is
 *   the same point; the duals come back divided by the same power.
 * - A result DAQP calls optimal on the proximal path is checked against the
 *   KKT conditions relative to the problem's own terms, which no absolute
 *   test can be, and is optimal_inexact when it fails. That covers what
 *   scaling cannot: a semidefinite QP whose costs are small in H's null
 *   space.
 * - A QP whose costs are all below 1 in size is given an eta relative to
 *   them, where DAQP's automatic one is absolute (zuqp#42): its stop then
 *   bounds the stationarity residual relative to the costs, as the check
 *   does.
 * - A boxed QP whose costs dwarf its curvature (zuqp#50) is solved by
 *   proximal iterations, whose factor is well conditioned, rather than
 *   through an LDP that loses x to cancellation.
 *
 * DAQP's branch and bound with a singular H regularises it with fixed
 * weights and branches on that problem (daqp_prox.c:605-623), so its
 * incumbent is the regularised problem's optimum: biased where a direction
 * has no finite bound (weight 1), and solved past primal_tol where a box is
 * wide (weight 1/w^2, zuqp#37). Two more remedies:
 *
 * - A binary with no curvature is regularised exactly: delta/2 (x_i -
 *   l_i)(x_i - u_i) is 0 at both of its sides, so the problem is the same
 *   and H has curvature there.
 * - The incumbent's leaf, every binary fixed at its side, is solved again
 *   as a continuous problem (zqp_result.c), and compared here.
 *
 * Plain C: it calls neither R nor DAQP. */
#include <math.h>
#include <stddef.h>
#include <string.h>

#include "zqp.h"

/* k such that max|f| times 2^k is in [1, 2), when H is NULL and
 * 0 < max|f| < 1; 0 otherwise. At most ZQP_MAX_F_EXP, so 2^k is a finite
 * double: a subnormal max|f| below 2^-1023 is scaled only to below 1. */
/* zuqp#65: 1 when H is given and every entry is 0, an LP by another name. */
static int all_zero_h(const zqp_problem *p) {
  const size_t nn = (size_t)p->n * p->n;
  size_t i;
  if (p->H == NULL) return 0;
  for (i = 0; i < nn; i++)
    if (p->H[i] != 0) return 0;
  return 1;
}

static int cost_exponent(const zqp_problem *p) {
  double big = 0;
  int j, e, k;
  /* zuqp#65: an H of zeros is an LP's, and its small costs are scaled as
   * an LP's are. */
  if (p->H != NULL && !all_zero_h(p)) return 0;
  for (j = 0; j < p->n; j++)
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
  /* f = 0 is left as it is: every feasible point is optimal. */
  if (!(big > 0) || big >= 1) return 0;
  /* big = m 2^e with m in [0.5, 1), so big 2^(1 - e) is in [1, 2). */
  (void)frexp(big, &e);
  k = 1 - e;
  return k > ZQP_MAX_F_EXP ? ZQP_MAX_F_EXP : k;
}

/* zuqp#47: k such that the larger of max|H_ij| and max|f_j| times 2^k is
 * in [1, 2), for a QP whose off-diagonal entries are all at most zero_tol
 * in size, one of them not 0, and whose H and f are all below 1 in size; 0
 * otherwise. DAQP's test of a diagonal H is absolute (utils.c:420), so it
 * would drop those entries and solve another problem. p->H holds the
 * caller's H (with exact regularisation's diagonal) and p->f the costs as
 * formed. The costs bound k too: scaling H alone into [1, 2) put f at up to
 * 1e15 times H, where DAQP returned points off the constraints by order 1
 * as optimal (design section 8). */
static int objective_exponent(const zqp_problem *p) {
  const int n = p->n;
  const double tol = p->settings.zero_tol;
  double big = 0;
  int off = 0, i, j, e;
  if (p->H == NULL) return 0;
  if (all_zero_h(p)) return cost_exponent(p);
  for (i = 0; i < n; i++) {
    for (j = 0; j < n; j++) {
      const double h = fabs(p->H[(size_t)i * n + j]);
      if (h > big) big = h;
      if (i == j || h == 0) continue;
      /* An entry DAQP reads as off the diagonal: no misreading. */
      if (h > tol) return 0;
      off = 1;
    }
  }
  for (j = 0; j < n; j++)
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
  /* Exactly diagonal, which DAQP's diagonal path solves relative to H's
   * scale; or an objective with an entry of 1 or more, which DAQP's
   * absolute tolerances already suit. */
  if (!off || !(big < 1)) return 0;
  /* At most ZQP_MAX_F_EXP, as for an LP's costs: 2^k and the settings
   * scaled by it stay finite, and a subnormal big is scaled only to below
   * 1. */
  (void)frexp(big, &e);
  return 1 - e > ZQP_MAX_F_EXP ? ZQP_MAX_F_EXP : 1 - e;
}

/* H and f times 2^k, exactly: k puts every entry below 2, so nothing
 * overflows, and a power of two times a double below 1 never rounds. */
static void scale_objective(zqp_problem *p, int k) {
  const size_t nn = (size_t)p->n * p->n;
  size_t i;
  if (k <= 0) return;
  for (i = 0; i < nn; i++) p->H[i] = ldexp(p->H[i], k);
  for (i = 0; i < (size_t)p->n; i++) p->f[i] = ldexp(p->f[i], k);
}

void zqp_unscale_objective(zqp_problem *p) {
  const size_t nn = (size_t)p->n * p->n;
  size_t i;
  if (p->H == NULL || p->f_exp <= 0) return;
  for (i = 0; i < nn; i++) p->H[i] = ldexp(p->H[i], -p->f_exp);
  /* Under exact regularisation f is formed again from f_user. */
  if (p->reg == NULL)
    for (i = 0; i < (size_t)p->n; i++) p->f[i] = ldexp(p->f[i], -p->f_exp);
  p->f_exp = 0;
}

void zqp_form_eta(zqp_problem *p) {
  double big = 0, floor_ = 0, bx = 1, eta;
  int j;
  p->settings.eta_prox = p->user_eta_prox;
  /* An LP is scaled instead (D23), and an eta the caller set is theirs. */
  if (p->H == NULL || !(p->user_eta_prox < 0)) return;
  for (j = 0; j < p->n; j++)
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
  /* f = 0 needs no stop relative to it, and max|f| >= 1 is DAQP's own. */
  if (!(big > 0) || big >= 1) return;
  for (j = 0; j < p->n; j++) {
    const double h = fabs(p->H[(size_t)j * p->n + j]);
    const double l = fabs(p->blower[j]), u = fabs(p->bupper[j]);
    if (h > floor_) floor_ = h;
    if (l < DAQP_INF && l > bx) bx = l;
    if (u < DAQP_INF && u > bx) bx = u;
  }
  floor_ = ZQP_ETA_FLOOR * floor_ * bx;
  if (floor_ > big) big = floor_;
  if (big >= 1) return;
  eta = DAQP_AUTO_ETA_CAP;
  if (p->settings.dual_tol != DAQP_DEFAULT_DUAL_TOL &&
      0.1 * p->settings.dual_tol < eta)
    eta = 0.1 * p->settings.dual_tol;
  p->settings.eta_prox = eta * big;
}

void zqp_form_prox(zqp_problem *p) {
  double hmax = 0, fmax = 0, bx = 1;
  int j;
  p->settings.eps_prox = p->user_eps_prox;
  /* An LP is on the proximal path already, and an eps_prox the caller set
   * (positive, or 0) is theirs. */
  if (p->H == NULL || !(p->user_eps_prox < 0)) return;
  for (j = 0; j < p->n; j++) {
    const double h = fabs(p->H[(size_t)j * p->n + j]);
    const double l = p->blower[j], u = p->bupper[j];
    /* x's scale is the box's: a variable without two finite bounds has
     * none, and proximal steps of size max|f| / eps might not reach it. */
    if (!(l > -DAQP_INF) || !(u < DAQP_INF)) return;
    if (h > hmax) hmax = h;
    if (fabs(p->f[j]) > fmax) fmax = fabs(p->f[j]);
    if (fabs(l) > bx) bx = fabs(l);
    if (fabs(u) > bx) bx = fabs(u);
  }
  /* No curvature at all: DAQP's automatic regularisation already takes
   * the proximal path. */
  if (!(hmax > 0) || !(fmax > ZQP_PROX_RATIO * hmax * bx)) return;
  p->settings.eps_prox = -p->user_eps_prox;
}

void zqp_form_costs(zqp_problem *p) {
  int j, k;
  if (p->reg != NULL) {
    /* Exact regularisation (zuqp#35): reg[j]/2 (x_j - l_j)(x_j - u_j) is
     * reg[j]/2 x_j^2 - reg[j] (l_j + u_j)/2 x_j + reg[j] l_j u_j / 2, whose
     * square is on H's diagonal; the linear part goes into f, and the
     * constant lowers the bound on the objective. Its costs are never
     * scaled alone, as an LP's are; only with H, below. */
    double c = 0;
    for (j = 0; j < p->n; j++) {
      const double r = p->reg[j];
      p->f[j] = p->f_user[j];
      if (!(r > 0)) continue;
      p->f[j] -= r * (0.5 * p->blower[j] + 0.5 * p->bupper[j]);
      c += 0.5 * r * p->blower[j] * p->bupper[j];
    }
    p->reg_const = c;
    /* zuqp#47: H and the formed f scaled together, when DAQP would take H
     * for diagonal; the bound is the caller's less c, in DAQP's units. */
    k = objective_exponent(p);
    scale_objective(p, k);
    p->f_exp = k;
    /* zuqp#58: the constant goes to DAQP as its fval_offset
     * (zqp_fval_offset()). zuqp#59: DAQP is given no bound, which
     * zqp_result() checks on the caller's objective instead. */
    p->settings.fval_bound = HUGE_VAL;
    p->settings.abs_subopt =
        k > 0 ? ldexp(p->user_abs_subopt, k) : p->user_abs_subopt;
    zqp_form_eta(p);
    zqp_form_prox(p);
    return;
  }
  /* D23 for an LP, zuqp#47 for a QP that DAQP would take as diagonal. */
  k = p->H == NULL ? cost_exponent(p) : objective_exponent(p);
  p->f_exp = k;
  p->reg_const = 0;
  /* Untouched when k is 0, to the bit. A power of two times a cost below 2
   * in size neither overflows nor rounds, so the caller's f is
   * ldexp(f, -k) exactly; the same holds for a QP's H and f. */
  if (p->H != NULL) {
    scale_objective(p, k);
  } else {
    for (j = 0; k > 0 && j < p->n; j++) p->f[j] = ldexp(p->f[j], k);
  }
  /* The objective DAQP sees is the caller's times 2^k, so its absolute
   * tolerance is too; rel_subopt is relative. zuqp#59: DAQP compares
   * fval_bound with its own objective, J + f'H^-1 f / 2 or the proximal
   * subproblem's (daqp.c), not the caller's J, so it is given no bound;
   * zqp_result() checks the caller's after the solve. */
  p->settings.fval_bound = HUGE_VAL;
  p->settings.abs_subopt =
      k > 0 ? ldexp(p->user_abs_subopt, k) : p->user_abs_subopt;
  zqp_form_eta(p);
  zqp_form_prox(p);
}

void zqp_cap_regularisation(zqp_problem *p) {
  const int n = p->n;
  int j;
  if (p->reg == NULL) return;
  zqp_unscale_objective(p);
  for (j = 0; j < n; j++) {
    const double h = fabs(0.5 * p->blower[j] + 0.5 * p->bupper[j]);
    double cap;
    if (!(p->reg[j] > 0) || p->f_user[j] == 0 || !(h > 0)) continue;
    cap = ldexp(fabs(p->f_user[j]), 26) / h;
    if (!(p->reg[j] > cap)) continue;
    if (cap < 1e-8) cap = 0;
    p->reg[j] = cap;
    p->H[(size_t)j * n + j] = cap;
  }
  zqp_form_costs(p);
}

double zqp_fval_offset(const zqp_problem *p) {
  return p->reg != NULL ? ldexp(p->reg_const, p->f_exp) : 0;
}

void zqp_regularise_binaries(zqp_problem *p) {
  const int n = p->n;
  double delta = 0;
  int i, j;
  if (p->reg == NULL || p->H == NULL) return;
  /* H's largest curvature: the regularised binaries' pivots are no smaller
   * than any other, so DAQP's factorisation never takes them for singular,
   * and H and f scaled together scale delta with them. */
  for (i = 0; i < n; i++)
    if (p->H[(size_t)i * n + i] > delta) delta = p->H[(size_t)i * n + i];
  for (i = 0; i < n; i++) {
    /* No curvature: every entry of the binary's row and column is 0, so
     * the new term couples it to nothing. */
    int none = delta > 0 && (p->sense[i] & DAQP_BINARY) != 0;
    for (j = 0; none && j < n; j++)
      none = p->H[(size_t)i * n + j] == 0 && p->H[(size_t)j * n + i] == 0;
    p->reg[i] = none ? delta : 0;
  }
  for (i = 0; i < n; i++)
    if (p->reg[i] > 0) p->H[(size_t)i * n + i] = p->reg[i];
}

/* The caller's cost of x_j: D23's scaling undone, exactly. */
static double user_cost(const zqp_problem *p, int j) {
  if (p->reg != NULL) return p->f_user[j];
  return p->f_exp > 0 ? ldexp(p->f[j], -p->f_exp) : p->f[j];
}

/* Whether row j of H is exact regularisation's alone, and so not the
 * caller's (whose row is zero). */
static int regularised(const zqp_problem *p, int j) {
  return p->reg != NULL && p->reg[j] > 0;
}

double zqp_objective(const zqp_problem *p, const double *x) {
  const int n = p->n;
  double quad = 0, lin = 0;
  int i, j;
  for (i = 0; i < n; i++) lin += user_cost(p, i) * x[i];
  if (p->H != NULL) {
    for (j = 0; j < n; j++) {
      const double *Hj = p->H + (size_t)j * n;
      double s = 0;
      /* A regularised row holds reg[j] on its diagonal and zeros, and its
       * column zeros elsewhere: leaving the row out leaves the caller's. */
      if (regularised(p, j)) continue;
      for (i = 0; i < n; i++) s += Hj[i] * x[i];
      quad += x[j] * s;
    }
    /* H times 2^f_exp (zuqp#47): the same bits as the caller's H's sum. */
    if (p->f_exp > 0) quad = ldexp(quad, -p->f_exp);
  }
  return 0.5 * quad + lin;
}

/* sum |f_j x_j| + sum |H_ij x_i x_j| / 2, the caller's: the scale of the
 * objective's terms. */
static double objective_terms(const zqp_problem *p, const double *x) {
  const int n = p->n;
  double quad = 0, lin = 0;
  int i, j;
  for (i = 0; i < n; i++) lin += fabs(user_cost(p, i) * x[i]);
  if (p->H != NULL) {
    for (j = 0; j < n; j++) {
      const double *Hj = p->H + (size_t)j * n;
      if (regularised(p, j)) continue;
      for (i = 0; i < n; i++) quad += fabs(Hj[i] * x[i] * x[j]);
    }
    if (p->f_exp > 0) quad = ldexp(quad, -p->f_exp);
  }
  return 0.5 * quad + lin;
}

void zqp_fix_binaries(const zqp_problem *p, const double *x, zqp_problem *q) {
  double *lo = q->blower, *up = q->bupper, *H = q->H, *f = q->f;
  int *sense = q->sense;
  const int n = p->n;
  int i, j;
  *q = *p;
  q->blower = lo;
  q->bupper = up;
  q->sense = sense;
  /* The caller's leaf, without exact regularisation: with the binaries
   * fixed its terms are constants, and its linear part would be a large
   * term in D23's scale wherever the costs are small. */
  if (p->reg != NULL) {
    memcpy(H, p->H, (size_t)n * n * sizeof(double));
    for (i = 0; i < n; i++)
      if (p->reg[i] > 0) H[(size_t)i * n + i] = 0;
    q->H = H;
    q->f = p->f_user;
    /* zuqp#47: p's H, and so the leaf's, is the caller's times 2^f_exp;
     * its costs follow, in q's own array. */
    if (p->f_exp > 0) {
      for (j = 0; j < n; j++) f[j] = ldexp(p->f_user[j], p->f_exp);
      q->f = f;
    }
    q->reg = NULL;
    q->f_user = NULL;
    q->reg_const = 0;
  }
  for (i = 0; i < p->m; i++) {
    double at = 0;
    lo[i] = p->blower[i];
    up[i] = p->bupper[i];
    sense[i] = p->sense[i] & ~DAQP_BINARY;
    if (!(p->sense[i] & DAQP_BINARY)) continue;
    if (i < n) {
      at = x[i];
    } else {
      const double *Ai = p->A + (size_t)(i - n) * n;
      for (j = 0; j < n; j++) at += Ai[j] * x[j];
    }
    /* The incumbent's side: the nearer, as the binary snap reads it. */
    if (fabs(at - lo[i]) <= fabs(at - up[i]))
      up[i] = lo[i];
    else
      lo[i] = up[i];
    sense[i] = DAQP_ACTIVE + DAQP_IMMUTABLE;
  }
  q->has_binary = 0;
  /* The leaf's own eta, from its costs and bounds (zuqp#42), and its own
   * eps_prox (zuqp#50). */
  zqp_form_eta(q);
  zqp_form_prox(q);
  /* DAQP stops a solve whose objective passes fval_bound (daqp.c:37), and
   * the caller's is for the tree, in its terms. */
  q->settings.fval_bound = HUGE_VAL;
}

void zqp_flip_leaf(const zqp_problem *q, int i, double side, zqp_problem *r) {
  double *lo = r->blower, *up = r->bupper;
  int *sense = r->sense;
  *r = *q;
  r->blower = lo;
  r->bupper = up;
  r->sense = sense;
  memcpy(lo, q->blower, (size_t)q->m * sizeof(double));
  memcpy(up, q->bupper, (size_t)q->m * sizeof(double));
  lo[i] = up[i] = side;
  /* The leaf's own eta and eps_prox (zuqp#42, zuqp#50): its bounds are
   * not q's, and eps_prox reads their size. */
  zqp_form_eta(r);
  zqp_form_prox(r);
}

/* zuqp#69: sum |f_j| min(1, max(|l_j|, |u_j|)) over the variables with two
 * finite bounds, the caller's costs over the box: a scale for the objective
 * that does not vanish where x does. */
static double box_terms(const zqp_problem *p) {
  double t = 0;
  int j;
  for (j = 0; j < p->n; j++) {
    const double l = fabs(p->blower[j]), u = fabs(p->bupper[j]);
    double b;
    if (!(l < DAQP_INF) || !(u < DAQP_INF)) continue;
    b = l > u ? l : u;
    t += fabs(user_cost(p, j)) * (b < 1 ? b : 1);
  }
  return t;
}

double zqp_incumbent_gap(const zqp_problem *p, const double *x_bnb,
                         const double *x_re) {
  const double tb = objective_terms(p, x_bnb), tr = objective_terms(p, x_re);
  const double fl = box_terms(p);
  double t = tb > tr ? tb : tr;
  const double d = zqp_objective(p, x_bnb) - zqp_objective(p, x_re);
  /* At an optimum at the origin both points' terms are 0, and the
   * re-solve's rounding, over itself, was the whole gap (zuqp#69). */
  if (fl > t) t = fl;
  if (!isfinite(d) || !isfinite(t)) return NAN;
  /* Every term 0: both objectives are 0, and nothing is off. */
  return t > 0 ? d / t : 0;
}

double zqp_leaf_bound(const zqp_problem *p, const zqp_problem *q,
                      const double *lam, double *dec) {
  double sum = 0;
  int i;
  for (i = 0; i < p->m; i++) {
    double step, d;
    dec[i] = 0;
    /* A binary whose sides are the same has no other leaf. */
    if (!(p->sense[i] & DAQP_BINARY) || p->blower[i] == p->bupper[i])
      continue;
    /* q fixes binary i at one of p's sides: the step is to the other. */
    step = q->blower[i] == p->blower[i] ? p->bupper[i] - p->blower[i]
                                        : p->blower[i] - p->bupper[i];
    /* lam is in the units of the problem DAQP solved, 2^f_exp times the
     * caller's (D23, zuqp#47): exactly, as a power of two. */
    d = lam[i] * step;
    if (p->f_exp > 0) d = ldexp(d, -p->f_exp);
    dec[i] = d;
    if (d > 0) sum += d;
  }
  return sum;
}

/* The caller's abs_subopt and rel_subopt at the objective J. */
static double user_subopt(const zqp_problem *p, double J) {
  return p->user_abs_subopt + p->settings.rel_subopt * fabs(J);
}

double zqp_leaf_tol(const zqp_problem *p, const double *x) {
  return ZQP_BNB_TOL * objective_terms(p, x) +
         user_subopt(p, zqp_objective(p, x));
}

int zqp_leaf_beats(const zqp_problem *p, const double *x, const double *y) {
  const double tx = objective_terms(p, x), ty = objective_terms(p, y);
  const double jx = zqp_objective(p, x);
  const double d = jx - zqp_objective(p, y);
  /* NaN compares false: no better leaf. */
  return isfinite(d) &&
         d > ZQP_BNB_TOL * (tx > ty ? tx : ty) + user_subopt(p, jx);
}

int zqp_leaf_worse(const zqp_problem *p, const double *x, const double *y) {
  const double jx = zqp_objective(p, x);
  const double d = zqp_objective(p, y) - jx;
  /* NaN compares false: not known to be worse. */
  return isfinite(d) &&
         d > ZQP_KKT_TOL * objective_terms(p, y) + user_subopt(p, jx);
}

/* zuqp#67: an LP's check, per variable. The largest of |g_j| over the
 * largest term of its own row, |f_j|, |lam_j| and every |A_ij lam_i|,
 * floored at ZQP_PV_FLOOR of the largest term of the problem, so that a
 * variable whose terms are all rounding is measured against that. */
#define ZQP_PV_FLOOR 1e-11
static double per_variable(const zqp_problem *p, const double *lam,
                           double *g) {
  const int n = p->n, r = p->m - p->n;
  double worst = 0, data = 0, gbig = 0, fl;
  int i, j;
  for (j = 0; j < n; j++) {
    if (fabs(p->f[j]) > gbig) gbig = fabs(p->f[j]);
    if (fabs(lam[j]) > gbig) gbig = fabs(lam[j]);
    for (i = 0; i < r; i++) {
      const double t = fabs(p->A[(size_t)i * n + j] * lam[n + i]);
      if (t > gbig) gbig = t;
    }
  }
  fl = ZQP_PV_FLOOR * gbig;
  for (j = 0; j < n; j++) {
    double big = fabs(p->f[j]);
    if (big > data) data = big;
    g[j] = p->f[j] + lam[j];
    if (fabs(lam[j]) > big) big = fabs(lam[j]);
    for (i = 0; i < r; i++) {
      const double t = p->A[(size_t)i * n + j] * lam[n + i];
      g[j] += t;
      if (fabs(t) > big) big = fabs(t);
    }
    if (!isfinite(g[j])) return NAN;
    if (big < fl) big = fl;
    if (big > 0 && fabs(g[j]) / big > worst) worst = fabs(g[j]) / big;
  }
  /* f = 0 (zuqp#62): every feasible point is optimal. */
  if (data == 0) return 0;
  return worst;
}

double zqp_relative_stationarity(const zqp_problem *p, const double *x,
                                 const double *lam, double *g) {
  const int n = p->n, r = p->m - p->n;
  double big = 0, worst = 0, data = 0;
  int i, j;
  if (p->H == NULL) return per_variable(p, lam, g);
  for (j = 0; j < n; j++) {
    double hx = 0;
    if (p->H != NULL) {
      const double *Hj = p->H + (size_t)j * n;
      for (i = 0; i < n; i++) {
        /* Each term, not their sum: H x is 0 to rounding where x is in
         * H's null space, and its rounding is relative to the terms. */
        const double t = Hj[i] * x[i];
        hx += t;
        if (fabs(t) > data) data = fabs(t);
      }
    }
    g[j] = hx + p->f[j] + lam[j];
    if (fabs(p->f[j]) > data) data = fabs(p->f[j]);
    if (fabs(lam[j]) > big) big = fabs(lam[j]);
  }
  if (data > big) big = data;
  for (i = 0; i < r; i++) {
    const double *Ai = p->A + (size_t)i * n;
    const double y = lam[n + i];
    if (y == 0) continue;
    for (j = 0; j < n; j++) {
      const double t = Ai[j] * y;
      g[j] += t;
      if (fabs(t) > big) big = fabs(t);
    }
  }
  for (j = 0; j < n; j++) {
    /* A non-finite entry is no certificate: NaN, which fails the check. */
    if (!isfinite(g[j])) return NAN;
    if (fabs(g[j]) > worst) worst = fabs(g[j]);
  }
  /* f = 0 and H x = 0 term by term (zuqp#62): the objective is 0 at x,
   * which for a positive semidefinite H is its minimum, so a feasible x is
   * optimal whatever the multipliers DAQP's working set left. */
  if (data == 0) return 0;
  /* Every term 0 sums to 0: nothing to be relative to, and nothing off. */
  return big > 0 ? worst / big : 0;
}

double zqp_primal_violation(const zqp_problem *p, const double *x) {
  const int n = p->n, m = p->m;
  double worst = 0, big = 1;
  int i, j;
  for (i = 0; i < m; i++) {
    double v, d = 0;
    if (i < n) {
      v = x[i];
    } else {
      const double *Ai = p->A + (size_t)(i - n) * n;
      v = 0;
      for (j = 0; j < n; j++) v += Ai[j] * x[j];
      if (fabs(v) > big) big = fabs(v);
    }
    if (!isfinite(v)) return NAN;
    if (p->blower[i] > -DAQP_INF && fabs(p->blower[i]) > big)
      big = fabs(p->blower[i]);
    if (p->bupper[i] < DAQP_INF && fabs(p->bupper[i]) > big)
      big = fabs(p->bupper[i]);
    if (v < p->blower[i]) d = p->blower[i] - v;
    if (v > p->bupper[i]) d = v - p->bupper[i];
    if (d > worst) worst = d;
  }
  return worst / big;
}

int zqp_psd(const double *H, int n, double *w) {
  const size_t nn = (size_t)n * n;
  double hmax = 0, tol;
  size_t q;
  int k, i, j;
  memcpy(w, H, nn * sizeof(double));
  for (q = 0; q < nn; q++)
    if (fabs(w[q]) > hmax) hmax = fabs(w[q]);
  if (hmax == 0) return 1;
  tol = ZQP_PSD_TOL * hmax;
  for (k = 0; k < n; k++) {
    int pk = k;
    double piv;
    for (i = k + 1; i < n; i++)
      if (w[(size_t)i * n + i] > w[(size_t)pk * n + pk]) pk = i;
    if (pk != k) {
      /* The largest pivot left first: rows and columns k and pk swapped. */
      for (j = 0; j < n; j++) {
        const double t = w[(size_t)k * n + j];
        w[(size_t)k * n + j] = w[(size_t)pk * n + j];
        w[(size_t)pk * n + j] = t;
      }
      for (i = 0; i < n; i++) {
        const double t = w[(size_t)i * n + k];
        w[(size_t)i * n + k] = w[(size_t)i * n + pk];
        w[(size_t)i * n + pk] = t;
      }
    }
    piv = w[(size_t)k * n + k];
    if (!(piv > tol)) {
      /* The largest pivot left is at most the tolerance: what is left
       * must be 0 to it, as the rest of a semidefinite matrix is. */
      for (i = k; i < n; i++)
        for (j = k; j < n; j++)
          if (!(fabs(w[(size_t)i * n + j]) <= tol)) return 0;
      return 1;
    }
    for (i = k + 1; i < n; i++) {
      const double l = w[(size_t)i * n + k] / piv;
      for (j = k + 1; j < n; j++) w[(size_t)i * n + j] -= l * w[(size_t)k * n + j];
    }
  }
  return 1;
}

int zqp_kkt_passes(double rho, int leaf) {
  /* NaN compares false, so it fails either way. */
  return rho <= (leaf ? ZQP_BNB_TOL : ZQP_KKT_TOL);
}
