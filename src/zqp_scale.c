/* zqp_scale.c: what zuqp does about DAQP's absolute proximal stop test
 * (D23, design section 8, zuqp#31).
 *
 * DAQP solves an LP, and a QP with a singular H, by proximal-point
 * iterations, and stops them at a fixed point: max|x - x_old| <= eta * eps
 * for an LP (daqp_prox.c:211), with eta at most 1e-6 unless max|f| is above
 * 1e4. A step moves x by about eps * |f|, so when the costs are small the
 * first steps look converged, and DAQP reports a point that is not optimal
 * with exit flag 1. Two remedies, both outside DAQP, which stays unpatched
 * (D19):
 *
 * - An LP whose costs are all below 1 in size is scaled by a power of two,
 *   so that DAQP solves one whose largest cost is in [1, 2). The solution is
 *   the same point; the duals come back divided by the same power.
 * - A result DAQP calls optimal on the proximal path is checked against the
 *   KKT conditions relative to the problem's own terms, which no absolute
 *   test can be, and is optimal_inexact when it fails. That covers what
 *   scaling cannot: a semidefinite QP whose costs are small in H's null
 *   space.
 *
 * Plain C: it calls neither R nor DAQP. */
#include <math.h>
#include <stddef.h>

#include "zqp.h"

/* k such that max|f| times 2^k is in [1, 2), when H is NULL and
 * 0 < max|f| < 1; 0 otherwise. At most ZQP_MAX_F_EXP, so 2^k is a finite
 * double: a subnormal max|f| below 2^-1023 is scaled only to below 1. */
static int cost_exponent(const zqp_problem *p) {
  double big = 0;
  int j, e, k;
  if (p->H != NULL) return 0;
  for (j = 0; j < p->n; j++)
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
  /* f = 0 is left as it is: every feasible point is optimal. */
  if (!(big > 0) || big >= 1) return 0;
  /* big = m 2^e with m in [0.5, 1), so big 2^(1 - e) is in [1, 2). */
  (void)frexp(big, &e);
  k = 1 - e;
  return k > ZQP_MAX_F_EXP ? ZQP_MAX_F_EXP : k;
}

void zqp_scale_costs(zqp_problem *p) {
  const int k = cost_exponent(p);
  int j;
  p->f_exp = k;
  /* Untouched when k is 0, to the bit. A power of two times a cost below 2
   * in size neither overflows nor rounds, so the caller's f is
   * ldexp(f, -k) exactly. */
  for (j = 0; k > 0 && j < p->n; j++) p->f[j] = ldexp(p->f[j], k);
  /* The objective DAQP sees is the caller's times 2^k, so its bound and its
   * absolute tolerance are too; rel_subopt is relative. A product past
   * DBL_MAX is +-Inf, which DAQP compares as the bound it stands for. */
  p->settings.fval_bound =
      k > 0 ? ldexp(p->user_fval_bound, k) : p->user_fval_bound;
  p->settings.abs_subopt =
      k > 0 ? ldexp(p->user_abs_subopt, k) : p->user_abs_subopt;
}

double zqp_relative_stationarity(const zqp_problem *p, const double *x,
                                 const double *lam, double *g) {
  const int n = p->n, r = p->m - p->n;
  double big = 0, worst = 0;
  int i, j;
  for (j = 0; j < n; j++) {
    double hx = 0;
    if (p->H != NULL) {
      const double *Hj = p->H + (size_t)j * n;
      for (i = 0; i < n; i++) {
        /* Each term, not their sum: H x is 0 to rounding where x is in
         * H's null space, and its rounding is relative to the terms. */
        const double t = Hj[i] * x[i];
        hx += t;
        if (fabs(t) > big) big = fabs(t);
      }
    }
    g[j] = hx + p->f[j] + lam[j];
    if (fabs(p->f[j]) > big) big = fabs(p->f[j]);
    if (fabs(lam[j]) > big) big = fabs(lam[j]);
  }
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
  /* Every term 0 sums to 0: nothing to be relative to, and nothing off. */
  return big > 0 ? worst / big : 0;
}
