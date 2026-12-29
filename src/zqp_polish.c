/* zqp_polish.c: polish (D20, design section 8), zuqp's own setting.
 *
 * DAQP stops its proximal-point iterations, which solve a singular H and a
 * linear program, on an absolute test, so on a problem whose terms are small
 * its x can be further from the optimum than its tolerances suggest. Polish
 * takes DAQP's final working set as the answer to which constraints bind,
 * and solves that equality-constrained problem's KKT system again with the
 * original H:
 *
 *   [ H_FF  A_RF' ] [ x_F ]   [ -f_F - H_FB x_B ]
 *   [ A_RF  0     ] [ y_R ] = [ b_R - A_RB x_B  ]
 *
 * with F the free variables (no bound in the working set), B the variables
 * held at a bound, R the rows in the working set at their sides b_R, and
 * y_R their multipliers in zuqp's signs (D16: H x + f + duals = 0). The
 * multipliers of the bounds then follow from stationarity. H_FF may be
 * singular (a split form b = p - q with both halves free), so the system is
 * solved for a correction to DAQP's point by LU with complete pivoting, which
 * reveals its rank: a direction with no pivot is left where DAQP put it.
 *
 * The polished point is kept only when it is at least as good: feasible to
 * within primal_tol (or no worse than DAQP's), every multiplier of an
 * inequality on its side's sign, and a KKT residual no larger than DAQP's.
 *
 * Plain C, with neither R nor DAQP called: the caller allocates the work
 * arrays. */
#include <math.h>
#include <stddef.h>
#include <string.h>

#include "zqp.h"

/* A pivot below this, relative to the largest, is no pivot: the system is
 * singular in that direction (H_FF of a split form, exactly). */
#define ZQP_POLISH_RANK_TOL 1e-12
/* A multiplier on the wrong side's sign by more than this, relative to the
 * size of the gradient's terms, means the working set is not optimal for the
 * polished point. */
#define ZQP_POLISH_SIGN_TOL 1e-9

/* The free variables and the active rows: the unknowns of the system. */
static int count_unknowns(const zqp_problem *p, const zqp_outcome *out) {
  int i, k = 0;
  for (i = 0; i < p->m; i++) k += i < p->n ? !out->active[i] : out->active[i];
  return k;
}

double zqp_polish_work_size(const zqp_problem *p, const zqp_outcome *out) {
  const double k = count_unknowns(p, out);
  /* The LU factor, then r, z and w (k each), x and the gradient (n each),
   * the multipliers and the row values (m each). */
  return k * k + 3 * k + 2.0 * p->n + 2.0 * p->m + 1;
}

double zqp_polish_iwork_size(const zqp_problem *p, const zqp_outcome *out) {
  /* The unknowns' constraint indices, the row and column permutations. */
  return 3.0 * count_unknowns(p, out) + 1;
}

/* The side a constraint in the working set is held at. */
static double side_of(const zqp_problem *p, const zqp_outcome *out, int i) {
  return out->lower[i] ? p->blower[i] : p->bupper[i];
}

/* g = H x + f + lam[0:n] + A' lam[n:m], the gradient of the Lagrangian, and
 * the rows' values A x into `rows` (m - n of them); `scale` the largest of
 * the terms g sums, and 1. */
static void gradient(const zqp_problem *p, const double *x, const double *lam,
                     double *g, double *rows, double *scale) {
  const int n = p->n, r = p->m - p->n;
  double big = 1;
  int i, j;
  for (j = 0; j < n; j++) {
    double hx = 0;
    if (p->H != NULL) {
      const double *Hj = p->H + (size_t)j * n;
      for (i = 0; i < n; i++) hx += Hj[i] * x[i];
    }
    g[j] = hx + p->f[j] + lam[j];
    if (fabs(hx) > big) big = fabs(hx);
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
    if (fabs(lam[j]) > big) big = fabs(lam[j]);
  }
  for (i = 0; i < r; i++) {
    const double *Ai = p->A + (size_t)i * n;
    double v = 0;
    for (j = 0; j < n; j++) {
      v += Ai[j] * x[j];
      if (lam[n + i] != 0) {
        const double t = Ai[j] * lam[n + i];
        g[j] += t;
        if (fabs(t) > big) big = fabs(t);
      }
    }
    rows[i] = v;
  }
  *scale = big;
}

/* zuqp#66: the largest term the gradient sums, every |H_ij x_j|, |f_j|,
 * |lam_j| and |A_ij lam_i|, without a floor: the scale of the sign test,
 * which a floor of 1, or of dual_tol, made absolute for small costs. */
static double terms_scale(const zqp_problem *p, const double *x,
                          const double *lam) {
  const int n = p->n, r = p->m - p->n;
  double big = 0;
  int i, j;
  for (j = 0; j < n; j++) {
    if (p->H != NULL) {
      const double *Hj = p->H + (size_t)j * n;
      for (i = 0; i < n; i++)
        if (fabs(Hj[i] * x[i]) > big) big = fabs(Hj[i] * x[i]);
    }
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
    if (fabs(lam[j]) > big) big = fabs(lam[j]);
  }
  for (i = 0; i < r; i++)
    for (j = 0; j < n; j++) {
      const double t = fabs(p->A[(size_t)i * n + j] * lam[n + i]);
      if (t > big) big = t;
    }
  return big;
}

/* The KKT residual of (x, lam) on the working set: the largest |g_j| over
 * every variable, over `scale`, and the largest distance of an active row
 * from its side, over the size of the sides and rows. */
static double kkt_residual(const zqp_problem *p, const zqp_outcome *out,
                           const double *x, const double *lam, double *g,
                           double *rows) {
  const int n = p->n, m = p->m;
  double scale, stat = 0, prim = 0, bscale = 1;
  int i, j;
  gradient(p, x, lam, g, rows, &scale);
  for (j = 0; j < n; j++)
    if (fabs(g[j]) > stat) stat = fabs(g[j]);
  for (i = n; i < m; i++) {
    double b, d;
    if (!out->active[i]) continue;
    b = side_of(p, out, i);
    d = fabs(rows[i - n] - b);
    if (d > prim) prim = d;
    if (fabs(b) > bscale) bscale = fabs(b);
    if (fabs(rows[i - n]) > bscale) bscale = fabs(rows[i - n]);
  }
  stat /= scale;
  prim /= bscale;
  return stat > prim ? stat : prim;
}

/* The largest violation of a bound or row by x, inactive ones included. */
static double violation(const zqp_problem *p, const double *x,
                        const double *rows) {
  const int n = p->n, m = p->m;
  double worst = 0;
  int i;
  for (i = 0; i < m; i++) {
    const double v = i < n ? x[i] : rows[i - n];
    double d = 0;
    if (v < p->blower[i]) d = p->blower[i] - v;
    if (v > p->bupper[i]) d = v - p->bupper[i];
    if (d > worst) worst = d;
  }
  return worst;
}

/* The right-hand side minus K z, the residual of the system, from the
 * problem's own arrays: for a free variable j, -(H x + f + A_R' y)_j; for an
 * active row i, b_i - A_i x. `x` holds z's free part (and the held bounds),
 * `lam` its multipliers. */
static void system_residual(const zqp_problem *p, const zqp_outcome *out,
                            const int *unknown, int k, const double *x,
                            const double *lam, double *g, double *rows,
                            double *res) {
  const int n = p->n;
  double scale;
  int a;
  gradient(p, x, lam, g, rows, &scale);
  for (a = 0; a < k; a++) {
    const int i = unknown[a];
    res[a] = i < n ? -g[i] : side_of(p, out, i) - rows[i - n];
  }
}

/* LU with complete pivoting of the k x k row-major K, in place: P K Q = L U.
 * Returns the rank, the number of pivots above ZQP_POLISH_RANK_TOL times the
 * first. */
static int lu_complete(double *K, int k, int *rp, int *cp) {
  int s, i, j;
  double first = 0;
  for (i = 0; i < k; i++) rp[i] = cp[i] = i;
  for (s = 0; s < k; s++) {
    int pr = s, pc = s;
    double big = 0, piv;
    for (i = s; i < k; i++)
      for (j = s; j < k; j++) {
        const double v = fabs(K[(size_t)i * k + j]);
        if (v > big) {
          big = v;
          pr = i;
          pc = j;
        }
      }
    if (s == 0) first = big;
    if (big == 0 || big <= ZQP_POLISH_RANK_TOL * first) return s;
    if (pr != s) {
      for (j = 0; j < k; j++) {
        const double t = K[(size_t)s * k + j];
        K[(size_t)s * k + j] = K[(size_t)pr * k + j];
        K[(size_t)pr * k + j] = t;
      }
      j = rp[s];
      rp[s] = rp[pr];
      rp[pr] = j;
    }
    if (pc != s) {
      for (i = 0; i < k; i++) {
        const double t = K[(size_t)i * k + s];
        K[(size_t)i * k + s] = K[(size_t)i * k + pc];
        K[(size_t)i * k + pc] = t;
      }
      i = cp[s];
      cp[s] = cp[pc];
      cp[pc] = i;
    }
    piv = K[(size_t)s * k + s];
    for (i = s + 1; i < k; i++) {
      double *Ki = K + (size_t)i * k;
      const double l = Ki[s] / piv;
      Ki[s] = l;
      if (l == 0) continue;
      for (j = s + 1; j < k; j++) Ki[j] -= l * K[(size_t)s * k + j];
    }
  }
  return k;
}

/* Solves K d = r from the factor, a basic solution when the rank is below
 * k: the directions without a pivot get 0. `w` is scratch of length k. */
static void lu_solve(const double *LU, int k, int rank, const int *rp,
                     const int *cp, const double *r, double *w, double *d) {
  int i, j;
  for (i = 0; i < rank; i++) {
    double v = r[rp[i]];
    for (j = 0; j < i; j++) v -= LU[(size_t)i * k + j] * w[j];
    w[i] = v;
  }
  for (i = rank - 1; i >= 0; i--) {
    double v = w[i];
    for (j = i + 1; j < rank; j++) v -= LU[(size_t)i * k + j] * w[j];
    w[i] = v / LU[(size_t)i * k + i];
  }
  for (i = 0; i < k; i++) d[i] = 0;
  for (i = 0; i < rank; i++) d[cp[i]] = w[i];
}

int zqp_polish(const zqp_problem *p, zqp_outcome *out, double *work,
               int *iwork) {
  const int n = p->n, m = p->m;
  const int k = count_unknowns(p, out);
  int *unknown = iwork, *rp = iwork + k, *cp = iwork + 2 * k;
  double *LU = work, *res = LU + (size_t)k * k, *z = res + k, *w = z + k;
  double *x = w + k, *g = x + n, *lam = g + n, *rows = lam + m;
  double before, after, norm, scale, tol;
  int a, b, i, j, rank;

  /* The unknowns, free variables first, then the active rows; and the
   * held bounds, exactly at their sides. */
  for (i = 0, a = 0; i < m; i++)
    if (i < n ? !out->active[i] : out->active[i]) unknown[a++] = i;
  for (i = 0; i < m; i++) {
    if (!out->active[i]) continue;
    if (fabs(side_of(p, out, i)) >= DAQP_INF) return 0;
  }
  memcpy(x, out->x, (size_t)n * sizeof(double));
  for (i = 0; i < n; i++)
    if (out->active[i]) x[i] = side_of(p, out, i);
  /* The rows' multipliers are DAQP's; the bounds' follow from
   * stationarity once x is polished. */
  for (i = 0; i < m; i++) lam[i] = i < n ? 0 : (out->active[i] ? out->lam[i] : 0);

  before = kkt_residual(p, out, out->x, out->lam, g, rows);

  /* K, by the unknowns' indices. */
  for (a = 0; a < k; a++) {
    const int ia = unknown[a];
    for (b = 0; b < k; b++) {
      const int ib = unknown[b];
      double v = 0;
      if (ia < n && ib < n) {
        if (p->H != NULL) v = p->H[(size_t)ia * n + ib];
      } else if (ia < n) {
        v = p->A[(size_t)(ib - n) * n + ia];
      } else if (ib < n) {
        v = p->A[(size_t)(ia - n) * n + ib];
      }
      LU[(size_t)a * k + b] = v;
    }
  }
  rank = lu_complete(LU, k, rp, cp);

  /* One correction step from DAQP's point. The system is linear, so the
   * step solves it up to rounding; further steps of refinement in the same
   * precision changed nothing measurable (design section 8). */
  system_residual(p, out, unknown, k, x, lam, g, rows, res);
  for (norm = 0, a = 0; a < k; a++)
    if (fabs(res[a]) > norm) norm = fabs(res[a]);
  if (norm > 0) {
    lu_solve(LU, k, rank, rp, cp, res, w, z);
    for (a = 0; a < k; a++) {
      const int ia = unknown[a];
      if (ia < n)
        x[ia] += z[a];
      else
        lam[ia] += z[a];
    }
  }

  /* The bounds' multipliers: stationarity, H x + f + lam + A' y = 0. */
  gradient(p, x, lam, g, rows, &scale);
  for (j = 0; j < n; j++)
    if (out->active[j]) lam[j] = -g[j];

  for (i = 0; i < n; i++)
    if (!isfinite(x[i])) return 0;
  for (i = 0; i < m; i++)
    if (!isfinite(lam[i])) return 0;

  after = kkt_residual(p, out, x, lam, g, rows);
  if (!(after <= before)) return 0;
  /* gradient() has left the polished rows' values in `rows`. */
  {
    double viol, viol0;
    viol = violation(p, x, rows);
    gradient(p, out->x, out->lam, g, rows, &scale);
    viol0 = violation(p, out->x, rows);
    if (viol > p->settings.primal_tol && viol > viol0) return 0;
    gradient(p, x, lam, g, rows, &scale);
  }
  /* A multiplier of an inequality on the wrong side's sign: negative at a
   * lower side, positive at an upper one (D16). */
  tol = ZQP_POLISH_SIGN_TOL * terms_scale(p, x, lam);
  for (i = 0; i < m; i++) {
    if (!out->active[i] || p->blower[i] == p->bupper[i]) continue;
    if (out->lower[i] ? lam[i] > tol : lam[i] < -tol) return 0;
  }

  memcpy(out->x, x, (size_t)n * sizeof(double));
  memcpy(out->lam, lam, (size_t)m * sizeof(double));
  out->polished = 1;
  return 1;
}
