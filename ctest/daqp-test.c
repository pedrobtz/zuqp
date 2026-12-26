/* DAQP as zuqp compiles it (src/Makevars: the same objects and flags,
 * through src/zqp_daqp.h), run without R (roadmap Stage 1). Each group
 * compares DAQP's answer with one that is known without DAQP:
 *
 *   example    DAQP's documented C example (docs/docs/c.md), whose solution
 *              the documentation does not print: its unconstrained minimiser
 *              -H\f = (-1, -1) is feasible, so it is the solution, with
 *              value -1; and the documentation's update f = (-1, 0), whose
 *              minimiser (1, 0) is feasible too, with value -1/2.
 *   generator  the known solutions below satisfy the KKT conditions with
 *              their own multipliers, so a wrong port cannot pass DAQP.
 *   generated  random QPs with a known solution, multipliers and value
 *              (ctest/generate.c, a port of DAQP's Julia generator), at
 *              condition numbers up to 1e5.
 *   equality   the same with some active constraints made equalities.
 *   timer      a 1e-9 s time_limit stops a solve that needs more than 32
 *              iterations (DAQP looks at the clock every 32) with
 *              DAQP_EXIT_TIMELIMIT and a non-zero solve time, and without
 *              the limit the same problem is solved (design D10, section
 *              19 criterion 4). Built without -DPROFILING it fails.
 *
 *   daqp-test             run every group; exit 0 when all pass
 *   daqp-test --perturb   move every group's oracle a little; exit 0 only
 *                         when every group then fails (the canary)
 */
#define ZQP_DAQP_UTILS
#include "zqp_daqp.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "generate.h"

static int perturb = 0;
static int failures = 0;

/* Under --perturb a failure is the expected outcome, so only the groups'
 * counts are printed. */
static int check(int ok, const char *group, const char *what) {
  if (!ok) {
    if (!perturb) printf("FAIL %s: %s\n", group, what);
    failures++;
  }
  return ok;
}

/* A group's verdict: passed, or under --perturb, failed as it must. */
static const char *verdict(int start) {
  if (perturb) return failures > start ? "ok   (moved)" : "FAIL (missed)";
  return failures == start ? "ok  " : "FAIL";
}

static double max_abs_diff(const double *a, const double *b, int n) {
  int i;
  double d = 0;
  for (i = 0; i < n; i++)
    if (fabs(a[i] - b[i]) > d) d = fabs(a[i] - b[i]);
  return d;
}

static double max_abs(const double *a, int n) {
  int i;
  double d = 0;
  for (i = 0; i < n; i++)
    if (fabs(a[i]) > d) d = fabs(a[i]);
  return d;
}

/* --- example ------------------------------------------------------------ */

static int test_example(void) {
  const char *g = "example";
  int start = failures;
  /* docs/docs/c.md, "Setting up the problem", as printed there. */
  int n = 2, m = 4, ms = 2;
  double H[4] = {1, 0, 0, 1};
  double f[2] = {1, 1};
  double A[4] = {1, 2, 1, -1};
  double bupper[4] = {1, 2, 3, 4};
  double blower[4] = {-1, -2, -3, -4};
  int sense[4] = {0, 0, 0, 0};
  DAQPProblem qp = {0};
  double x[2], lam[4], want[2] = {-1, -1}, want_value = -1;
  double f_new[2] = {-1, 0}, want_new[2] = {1, 0}, want_new_value = -0.5;
  DAQPResult res;
  DAQPWorkspace work;
  qp.n = n;
  qp.m = m;
  qp.ms = ms;
  qp.H = H;
  qp.f = f;
  qp.A = A;
  qp.bupper = bupper;
  qp.blower = blower;
  qp.sense = sense;
  if (perturb) {
    want[0] += 1e-4;
    want_new_value += 1e-4;
  }

  /* "Calling DAQP": daqp_quadprog() with the default settings. */
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  daqp_quadprog(&res, &qp, NULL);
  check(res.exitflag == DAQP_EXIT_OPTIMAL, g, "daqp_quadprog() exit flag");
  check(max_abs_diff(x, want, 2) <= 1e-12, g, "daqp_quadprog() x");
  check(fabs(res.fval - want_value) <= 1e-12, g, "daqp_quadprog() value");

  /* "Using a Workspace": set up once, solve, update f, solve again, free in
   * the documented order (design section 12). */
  memset(&work, 0, sizeof(work));
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  if (check(setup_daqp(&qp, &work, NULL) >= 0, g, "setup_daqp()")) {
    daqp_solve(&res, &work);
    check(res.exitflag == DAQP_EXIT_OPTIMAL, g, "workspace exit flag");
    check(max_abs_diff(x, want, 2) <= 1e-12, g, "workspace x");
    qp.f = f_new;
    res.exitflag = daqp_update_ldp(DAQP_UPDATE_v, &work, &qp);
    if (check(res.exitflag >= 0, g, "daqp_update_ldp(DAQP_UPDATE_v)")) {
      daqp_solve(&res, &work);
      check(res.exitflag == DAQP_EXIT_OPTIMAL, g, "updated exit flag");
      check(max_abs_diff(x, want_new, 2) <= 1e-12, g, "updated x");
      check(fabs(res.fval - want_new_value) <= 1e-12, g, "updated value");
    }
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
  }
  printf("%s %s: the documented problem and its update\n",
         verdict(start), g);
  return failures - start;
}

/* --- generated problems --------------------------------------------------- */

typedef struct {
  int n, m, ms, n_active, n_eq;
  double kappa;
  int count;
} config;

static void as_daqp(const zqp_test_qp *t, DAQPProblem *qp) {
  memset(qp, 0, sizeof(*qp));
  qp->n = t->n;
  qp->m = t->m;
  qp->ms = t->ms;
  qp->H = t->H;
  qp->f = t->f;
  qp->A = t->A;
  qp->bupper = t->bupper;
  qp->blower = t->blower;
  qp->sense = t->sense;
}

/* Each problem is solved twice.
 *
 * At DAQP's default settings, against DAQP's own contract: primal_tol =
 * 1e-6 lets it stop with a constraint that close to active left out of the
 * working set, so x is within the 1e-4 DAQP's Julia tests allow (the worst
 * seen in 1,000 problems a configuration was 1.4e-5, on a vertex of ten
 * random rows), and DAQP's own x and multipliers satisfy stationarity.
 *
 * At primal_tol = 1e-12, against the known answer: x within 1e-12 kappa,
 * the multipliers within 1e-7 kappa (relative; the worst seen were 3.5e-14
 * and 1.7e-9 kappa, on the same vertex problems), the value, and the same
 * active set with the same signs, so DAQP's sign convention (positive on
 * an upper side, negative on a lower one, design D16) is the generator's.
 * The bounds scale with the condition number because DAQP solves with a
 * factor of H, whose rounding error grows with it. */
typedef struct {
  double x, lam;
} worst_error;

static int same_signs(const double *a, const double *b, int m) {
  int i;
  for (i = 0; i < m; i++)
    if ((a[i] > 0) != (b[i] > 0) || (a[i] < 0) != (b[i] < 0)) return 0;
  return 1;
}

static void solve_and_check(const char *g, const char *what, zqp_test_qp *t,
                            int tight, worst_error *worst) {
  DAQPProblem qp;
  DAQPResult res;
  DAQPSettings settings;
  double *x = calloc((size_t)t->n, sizeof(double));
  double *lam = calloc((size_t)t->m, sizeof(double));
  double scale_x = 1 + max_abs(t->x, t->n), scale_lam = 1 + max_abs(t->lam, t->m);
  double dx, dlam, dvalue, tol_x, tol_lam, tol_value;
  zqp_kkt kkt;
  daqp_default_settings(&settings);
  if (tight) settings.primal_tol = 1e-12;
  as_daqp(t, &qp);
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  daqp_quadprog(&res, &qp, &settings);
  if (!check(res.exitflag == DAQP_EXIT_OPTIMAL, g, what)) {
    if (!perturb)
      printf("     %s: exit flag %d\n", tight ? "tight" : "defaults", res.exitflag);
  } else {
    dx = max_abs_diff(x, t->x, t->n) / scale_x;
    dlam = max_abs_diff(lam, t->lam, t->m) / scale_lam;
    dvalue = fabs(res.fval - t->fval) / (1 + fabs(t->fval));
    kkt = zqp_kkt_residuals(t, x, lam);
    tol_x = tight ? 1e-12 * t->kappa : 1e-4;
    tol_lam = 1e-7 * t->kappa;
    tol_value = tight ? 1e-12 * t->kappa : 1e-6;
    if (dx > worst->x) worst->x = dx;
    if (tight && dlam > worst->lam) worst->lam = dlam;
    if (!check(dx <= tol_x && dvalue <= tol_value &&
                   kkt.stationarity <= 1e-11 * t->kappa &&
                   (!tight || (dlam <= tol_lam && same_signs(lam, t->lam, t->m))),
               g, what) && !perturb)
      printf("     %s: x %.1e (tol %.1e), value %.1e, multipliers %.1e (tol %.1e),"
             " signs %s, stationarity %.1e\n",
             tight ? "tight" : "defaults", dx, tol_x, dvalue, dlam, tol_lam,
             same_signs(lam, t->lam, t->m) ? "same" : "differ", kkt.stationarity);
  }
  free(x);
  free(lam);
}

static int run_generated(const char *g, const config *cs, int n_configs,
                         uint64_t seed) {
  int start = failures, c, k, count = 0;
  worst_error worst = {0, 0}, worst_default = {0, 0};
  zqp_rng rng;
  zqp_rng_seed(&rng, seed);
  for (c = 0; c < n_configs; c++) {
    for (k = 0; k < cs[c].count; k++) {
      zqp_test_qp t;
      char what[160];
      if (zqp_generate_qp(&rng, cs[c].n, cs[c].m, cs[c].ms, cs[c].n_active,
                          cs[c].n_eq, cs[c].kappa, &t) != 0) {
        check(0, g, "zqp_generate_qp() refused its arguments");
        continue;
      }
      if (perturb) t.x[0] += 1e-3 * (1 + fabs(t.x[0]));
      snprintf(what, sizeof(what), "n %d, m %d, ms %d, %d active, %d equalities,"
               " kappa %g, problem %d", t.n, t.m, t.ms, t.n_active, t.n_eq,
               t.kappa, k);
      solve_and_check(g, what, &t, 0, &worst_default);
      solve_and_check(g, what, &t, 1, &worst);
      zqp_free_test_qp(&t);
      count++;
    }
  }
  printf("%s %s: %d problems, each solved to its known x, value, multipliers"
         " and active set (worst relative errors: x %.1e at the defaults,"
         " x %.1e and multipliers %.1e at primal_tol 1e-12)\n",
         verdict(start), g, count, worst_default.x, worst.x,
         worst.lam);
  return failures - start;
}

static const config inequality_configs[] = {
    {2, 4, 2, 1, 0, 10, 50},        {5, 10, 5, 3, 0, 10, 50},
    {20, 60, 20, 10, 0, 1e2, 50},   {50, 200, 25, 40, 0, 1e3, 20},
    {100, 500, 50, 80, 0, 1e2, 10}, {30, 100, 15, 25, 0, 1e5, 20},
    {10, 10, 10, 10, 0, 1e2, 20},   {10, 40, 0, 10, 0, 1e2, 20},
};

static const config equality_configs[] = {
    {5, 10, 5, 3, 2, 10, 50},
    {20, 60, 20, 10, 5, 1e2, 30},
    {50, 200, 25, 40, 20, 1e2, 10},
    {10, 30, 10, 10, 10, 1e2, 20},
};

#define N_CONFIGS(a) ((int)(sizeof(a) / sizeof((a)[0])))

/* The known solutions are solutions: each satisfies the KKT conditions
 * with its own multipliers, whatever DAQP does. */
static int test_generator(void) {
  const char *g = "generator";
  int start = failures, c, k, count = 0;
  zqp_rng rng;
  zqp_rng_seed(&rng, 20261226);
  for (c = 0; c < N_CONFIGS(inequality_configs) + N_CONFIGS(equality_configs);
       c++) {
    const config *cfg = c < N_CONFIGS(inequality_configs)
                            ? &inequality_configs[c]
                            : &equality_configs[c - N_CONFIGS(inequality_configs)];
    for (k = 0; k < 5; k++) {
      zqp_test_qp t;
      zqp_kkt kkt;
      int i, active = 0, eq = 0;
      if (zqp_generate_qp(&rng, cfg->n, cfg->m, cfg->ms, cfg->n_active,
                          cfg->n_eq, cfg->kappa, &t) != 0) {
        check(0, g, "zqp_generate_qp() refused its arguments");
        continue;
      }
      if (perturb) {
        for (i = 0; i < t.m; i++)
          if (t.lam[i] != 0) {
            t.lam[i] *= 1.01;
            break;
          }
      }
      kkt = zqp_kkt_residuals(&t, t.x, t.lam);
      check(kkt.stationarity <= 1e-10 * t.kappa, g, "stationarity at x*");
      check(kkt.infeasibility <= 1e-12 * t.kappa, g, "x* feasible");
      check(kkt.complementarity <= 1e-12 * t.kappa, g, "x* on its active sides");
      for (i = 0; i < t.m; i++) {
        active += t.lam[i] != 0;
        eq += t.sense[i] == DAQP_ACTIVE + DAQP_IMMUTABLE;
        if (t.sense[i] != 0) check(t.bupper[i] == t.blower[i], g, "equality sides");
      }
      check(active == cfg->n_active && eq == cfg->n_eq, g, "active and equality counts");
      zqp_free_test_qp(&t);
      count++;
    }
  }
  printf("%s %s: %d known solutions satisfy their KKT conditions\n",
         verdict(start), g, count);
  return failures - start;
}

/* --- timer ------------------------------------------------------------------ */

static int test_timer(void) {
  const char *g = "timer";
  int start = failures, want = DAQP_EXIT_TIMELIMIT;
  zqp_rng rng;
  zqp_test_qp t;
  DAQPProblem qp;
  DAQPResult res;
  DAQPSettings settings;
  double *x, *lam;
  zqp_rng_seed(&rng, 7);
  if (perturb) want = DAQP_EXIT_OPTIMAL;
  if (zqp_generate_qp(&rng, 100, 500, 50, 80, 0, 1e2, &t) != 0) {
    check(0, g, "zqp_generate_qp() refused its arguments");
    return 1;
  }
  x = calloc((size_t)t.n, sizeof(double));
  lam = calloc((size_t)t.m, sizeof(double));
  as_daqp(&t, &qp);

  /* Without a limit: solved, after more than 32 iterations, so that a
   * limit has a clock reading to stop at. */
  daqp_default_settings(&settings);
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  daqp_quadprog(&res, &qp, &settings);
  check(res.exitflag == DAQP_EXIT_OPTIMAL, g, "solved without a limit");
  check(res.iter > 32, g, "more than 32 iterations without a limit");

  /* With 1e-9 s. */
  daqp_default_settings(&settings);
  settings.time_limit = 1e-9;
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  daqp_quadprog(&res, &qp, &settings);
  check(res.exitflag == want, g, "time_limit = 1e-9 gives DAQP_EXIT_TIMELIMIT");
  check(res.solve_time > 0, g, "a non-zero solve time");
  check(res.setup_time > 0, g, "a non-zero setup time");
  printf("%s %s: time_limit 1e-9 stopped the solve with exit flag %d after %d"
         " iterations and %.2e s\n",
         verdict(start), g, res.exitflag, res.iter,
         res.solve_time);
  free(x);
  free(lam);
  zqp_free_test_qp(&t);
  return failures - start;
}

int main(int argc, char **argv) {
  int i, groups_failed = 0, groups = 0;
  for (i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--perturb") == 0) {
      perturb = 1;
    } else {
      fprintf(stderr, "usage: daqp-test [--perturb]\n");
      return 2;
    }
  }
  if (perturb) printf("(--perturb: every oracle moved; every group must fail)\n");
  groups++, groups_failed += test_example() > 0;
  groups++, groups_failed += test_generator() > 0;
  groups++, groups_failed += run_generated("generated", inequality_configs,
                                           N_CONFIGS(inequality_configs),
                                           20261227) > 0;
  groups++, groups_failed += run_generated("equality", equality_configs,
                                           N_CONFIGS(equality_configs),
                                           20261228) > 0;
  groups++, groups_failed += test_timer() > 0;
  if (perturb) {
    printf("%s canary: %d of %d groups saw their oracle move\n",
           groups_failed == groups ? "ok  " : "FAIL", groups_failed, groups);
    return groups_failed == groups ? 0 : 1;
  }
  printf("%s %d of %d groups passed\n", groups_failed == 0 ? "ok  " : "FAIL",
         groups - groups_failed, groups);
  return groups_failed == 0 ? 0 : 1;
}
