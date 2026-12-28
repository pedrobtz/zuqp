/* zuqp's plain C, run without R (roadmap Stage 7): the files that include
 * no R header, src/zqp_run.c, src/zqp_scale.c, src/zqp_polish.c and
 * src/zqp_model_run.c, built as src/Makevars builds them and linked with
 * DAQP. The R suite checks them through R; this program checks them
 * directly, so that mutation testing (.github/workflows/mutation.yaml),
 * which cannot run R, sees what each line does. Each group compares with
 * an answer known without the code under test:
 *
 *   run         zqp_run_once() on generated problems with a known solution
 *               (ctest/generate.c), its multipliers and active set, and
 *               bit for bit against daqp_quadprog(), which takes the same
 *               path (design D14); a refused setup's outcome; equality
 *               elimination and n_prox of the problem DAQP solved (D19);
 *               a zero row's working-set bits.
 *   scale       zqp_scale_costs() (D23) at the edges of its threshold and
 *               of its exponent, against ldexp() and frexp() by hand.
 *   stationarity  zqp_relative_stationarity() on problems worked out by
 *               hand.
 *   polish      zqp_polish() (D20) on outcomes made up around known
 *               optima: kept and exact, and each of its refusals.
 *   model       zqp_model_*(): a model's solves against a cold
 *               zqp_run_once() of the problem it holds, after updates of
 *               each kind; a setup DAQP refuses, then redone; its arrays its
 *               own; and each of its allocations failed in turn
 *               (zqp_model_fail_alloc()).
 *
 *   zqp-test             run every group; exit 0 when all pass
 *   zqp-test --perturb   move every group's oracle; exit 0 only when every
 *                        group then fails (the canary)
 */
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "generate.h"
#include "zqp.h"

static int perturb = 0;
static int failures = 0;

static int check(int ok, const char *group, const char *what) {
  if (!ok) {
    if (!perturb) printf("FAIL %s: %s\n", group, what);
    failures++;
  }
  return ok;
}

static const char *verdict(int start) {
  if (perturb) return failures > start ? "ok   (moved)" : "FAIL (missed)";
  return failures == start ? "ok  " : "FAIL";
}

/* The oracle's value, moved under --perturb. */
static double want(double v) {
  return perturb ? v + 1e-3 * (1 + fabs(v)) : v;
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

/* --- problems and outcomes ----------------------------------------------- */

/* A zqp_problem over the caller's arrays, as zqp_pack.c leaves one: DAQP's
 * default settings, the caller's bound and tolerance recorded, nothing
 * scaled, no binaries, no polish. */
static void problem_of(zqp_problem *p, int n, int m, double *H, double *f,
                       double *A, double *blower, double *bupper,
                       int *sense) {
  memset(p, 0, sizeof(*p));
  p->n = n;
  p->m = m;
  p->ms = n;
  p->H = H;
  p->f = f;
  p->A = A;
  p->blower = blower;
  p->bupper = bupper;
  p->sense = sense;
  daqp_default_settings(&p->settings);
  p->user_fval_bound = p->settings.fval_bound;
  p->user_abs_subopt = p->settings.abs_subopt;
}

/* An outcome's arrays, every field set to a value no solve leaves, so that
 * a field the code fails to write is seen. */
static void outcome_alloc(zqp_outcome *out, int n, int m) {
  int i;
  memset(out, 0, sizeof(*out));
  out->x = malloc((size_t)n * sizeof(double));
  out->lam = malloc((size_t)m * sizeof(double));
  out->active = malloc((size_t)m * sizeof(int));
  out->lower = malloc((size_t)m * sizeof(int));
  for (i = 0; i < n; i++) out->x[i] = 99;
  for (i = 0; i < m; i++) {
    out->lam[i] = 99;
    out->active[i] = out->lower[i] = 7;
  }
  out->setup_flag = out->exitflag = out->iterations = out->nodes = 99;
  out->n_prox = out->reduced = 99;
  out->solve_time = out->setup_time = 99;
}

static void outcome_free(zqp_outcome *out) {
  free(out->x);
  free(out->lam);
  free(out->active);
  free(out->lower);
}

/* --- run ------------------------------------------------------------------- */

typedef struct {
  int n, m, ms, n_active, n_eq;
  double kappa;
  int count;
} config;

static const config run_configs[] = {
    {5, 10, 5, 3, 0, 10, 30},    {20, 60, 20, 10, 0, 1e2, 15},
    {10, 40, 10, 10, 0, 1e2, 15}, {10, 10, 10, 10, 0, 1e2, 10},
    {5, 10, 5, 3, 2, 10, 30},    {10, 30, 10, 10, 10, 1e2, 10},
};

#define N_OF(a) ((int)(sizeof(a) / sizeof((a)[0])))

/* zqp_run_once() against the known solution at primal_tol = 1e-12 (the
 * tolerances are daqp-test's), and against daqp_quadprog() of the same
 * problem and settings, to the bit: the same setup flags, so the same
 * path. The working set is the known one: a constraint is active when its
 * multiplier is not 0, at its lower side when the multiplier is negative
 * (D16); an equality is active. */
static void run_generated(const char *g, zqp_test_qp *t, int eq_reduction,
                          int *checked) {
  zqp_problem p;
  zqp_outcome out;
  DAQPProblem qp;
  DAQPResult res;
  double *x = malloc((size_t)t->n * sizeof(double));
  double *lam = malloc((size_t)t->m * sizeof(double));
  double scale_x = 1 + max_abs(t->x, t->n), scale_lam = 1 + max_abs(t->lam, t->m);
  int i, set_ok = 1, side_ok = 1;
  /* The generator's problems bound their first ms variables only: zuqp's
   * problems bound every one (D11), so the others are given infinite
   * bounds, as zqp_pack.c gives a missing bound. */
  if (t->ms != t->n) {
    check(0, g, "a generated problem without n bounds");
    return;
  }
  problem_of(&p, t->n, t->m, t->H, t->f, t->A, t->blower, t->bupper, t->sense);
  p.settings.primal_tol = 1e-12;
  p.settings.eq_reduction = eq_reduction;
  outcome_alloc(&out, t->n, t->m);
  zqp_run_once(&p, &out);

  memset(&qp, 0, sizeof(qp));
  qp.n = t->n;
  qp.m = t->m;
  qp.ms = t->ms;
  qp.H = t->H;
  qp.f = t->f;
  qp.A = t->A;
  qp.bupper = t->bupper;
  qp.blower = t->blower;
  qp.sense = t->sense;
  memset(&res, 0, sizeof(res));
  res.x = x;
  res.lam = lam;
  daqp_quadprog(&res, &qp, &p.settings);

  check(out.setup_flag >= 0, g, "setup flag");
  check(out.exitflag == DAQP_EXIT_OPTIMAL, g, "exit flag");
  check(max_abs_diff(out.x, t->x, t->n) / scale_x <= want(1e-12) * t->kappa,
        g, "x, against the known solution");
  check(max_abs_diff(out.lam, t->lam, t->m) / scale_lam <= 1e-7 * t->kappa,
        g, "multipliers, against the known ones");
  for (i = 0; i < t->m; i++) {
    const int is_eq = t->sense[i] != 0;
    if (out.active[i] != (is_eq || t->lam[i] != 0)) set_ok = 0;
    if (!is_eq && t->lam[i] != 0 && out.lower[i] != (t->lam[i] < 0)) side_ok = 0;
  }
  check(set_ok, g, "the working set is the known active set");
  check(side_ok, g, "the active sides are the multipliers' signs");
  check(memcmp(out.x, x, (size_t)t->n * sizeof(double)) == 0 &&
            memcmp(out.lam, lam, (size_t)t->m * sizeof(double)) == 0,
        g, "x and multipliers, bit for bit as daqp_quadprog()'s");
  check(out.exitflag == res.exitflag && out.iterations == res.iter &&
            out.nodes == res.nodes,
        g, "exit flag, iterations and nodes as daqp_quadprog()'s");
  check(out.iterations == (perturb ? -1 : res.iter), g, "iterations");
  check(out.n_prox == 0, g, "no proximal iterations for a positive definite H");
  check(out.reduced == (eq_reduction == DAQP_EQ_REDUCTION_ON && t->n_eq > 0),
        g, "equality elimination as eq_reduction asks");
  check(out.solve_time >= 0 && out.solve_time < 99 && out.setup_time >= 0 &&
            out.setup_time < 99,
        g, "the times are DAQP's");
  outcome_free(&out);
  free(x);
  free(lam);
  (*checked)++;
}

/* min 1/2 x'Hx + f'x over 0'x = 1, a row DAQP's setup refuses (-1, D19);
 * and a singular H with eps_prox = 0, which its factorisation refuses as
 * nonconvex. The outcome is the setup's flag and nothing ran. */
static void run_refused(const char *g) {
  double H[1] = {1}, f[1] = {1}, A[1] = {0}, lo[2] = {-DAQP_INF, 1},
         up[2] = {DAQP_INF, 1};
  double Hs[4] = {1, 1, 1, 1}, fs[2] = {1, -1}, los[2] = {-1, -1},
         ups[2] = {1, 1};
  int sense[2] = {0, DAQP_ACTIVE + DAQP_IMMUTABLE}, senses[2] = {0, 0};
  zqp_problem p;
  zqp_outcome out;

  problem_of(&p, 1, 2, H, f, A, lo, up, sense);
  outcome_alloc(&out, 1, 2);
  zqp_run_once(&p, &out);
  check(out.setup_flag == (perturb ? 0 : DAQP_EXIT_INFEASIBLE), g,
        "0'x = 1: the setup's flag");
  check(out.exitflag == DAQP_EXIT_INFEASIBLE, g, "0'x = 1: the exit flag");
  check(out.iterations == 0 && out.nodes == 0 && out.n_prox == 0 &&
            out.reduced == 0 && out.solve_time == 0,
        g, "0'x = 1: nothing ran");
  check(out.setup_time >= 0 && out.setup_time < 99, g,
        "0'x = 1: the setup's time");
  outcome_free(&out);

  problem_of(&p, 2, 2, Hs, fs, NULL, los, ups, senses);
  p.settings.eps_prox = 0;
  outcome_alloc(&out, 2, 2);
  zqp_run_once(&p, &out);
  check(out.setup_flag == DAQP_EXIT_NONCONVEX &&
            out.exitflag == DAQP_EXIT_NONCONVEX,
        g, "a singular H with eps_prox = 0: nonconvex");
  check(out.iterations == 0 && out.n_prox == 0, g,
        "a singular H with eps_prox = 0: nothing ran");
  outcome_free(&out);
}

/* D19: n_prox is of the problem DAQP solved. H = diag(1, 0) is singular,
 * but with the equality x2 = 1 eliminated what is left is 1/2 x1^2 + x1,
 * positive definite: no proximal iteration ran, though the full problem
 * would have needed them. Without elimination it does need them. The
 * solution is x = (-1, 1) either way. And an LP, which has no H, always
 * takes the proximal path. */
static void run_reduced(const char *g) {
  double H[4] = {1, 0, 0, 0}, f[2] = {1, 1}, A[2] = {0, 1};
  double lo[3] = {-DAQP_INF, -DAQP_INF, 1}, up[3] = {DAQP_INF, DAQP_INF, 1};
  int sense[3] = {0, 0, DAQP_ACTIVE + DAQP_IMMUTABLE};
  double sol[2] = {-1, 1};
  double flp[2] = {-1, -1}, Alp[2] = {1, 1}, lolp[3] = {0, 0, -DAQP_INF},
         uplp[3] = {1, 1, 1.5}, sollp_sum = 1.5;
  int senselp[3] = {0, 0, 0};
  zqp_problem p;
  zqp_outcome out;
  int policy;

  for (policy = DAQP_EQ_REDUCTION_OFF; policy <= DAQP_EQ_REDUCTION_ON;
       policy += 2) {
    const int on = policy == DAQP_EQ_REDUCTION_ON;
    problem_of(&p, 2, 3, H, f, A, lo, up, sense);
    p.settings.eq_reduction = policy;
    outcome_alloc(&out, 2, 3);
    zqp_run_once(&p, &out);
    check(out.exitflag == DAQP_EXIT_OPTIMAL &&
              max_abs_diff(out.x, sol, 2) <= want(1e-9),
          g, on ? "diag(1, 0), eliminated: x" : "diag(1, 0): x");
    check(out.reduced == on, g, on ? "eliminated" : "not eliminated");
    check(on ? out.n_prox == 0 : out.n_prox > 0, g,
          on ? "eliminated: n_prox of the reduced problem, 0"
             : "not eliminated: n_prox > 0");
    check(out.active[2] == 1, g, "the equality is in the working set");
    outcome_free(&out);
  }

  /* An LP with the equality x1 + x2 = 1 in [0, 1]^2, min x1: x = (0, 1).
   * An LP has a proximal term on every variable, so n_prox is the number of
   * variables of the problem DAQP solved (D19): 2 as it stands, and 1 once
   * the equality is eliminated, where the outer workspace still counts 2. */
  {
    double fe[2] = {1, 0}, Ae[2] = {1, 1}, loe[3] = {0, 0, 1}, upe[3] = {1, 1, 1};
    int sensee[3] = {0, 0, DAQP_ACTIVE + DAQP_IMMUTABLE};
    double sole[2] = {0, 1};
    for (policy = DAQP_EQ_REDUCTION_OFF; policy <= DAQP_EQ_REDUCTION_ON;
         policy += 2) {
      const int on = policy == DAQP_EQ_REDUCTION_ON;
      problem_of(&p, 2, 3, NULL, fe, Ae, loe, upe, sensee);
      p.settings.eq_reduction = policy;
      outcome_alloc(&out, 2, 3);
      zqp_run_once(&p, &out);
      check(out.exitflag == DAQP_EXIT_OPTIMAL &&
                max_abs_diff(out.x, sole, 2) <= want(1e-9),
            g, "an LP with an equality: x");
      check(out.reduced == on && out.n_prox == (on ? 1 : 2), g,
            on ? "an LP with an equality, eliminated: n_prox 1, of the reduced LP"
               : "an LP with an equality: n_prox 2");
      outcome_free(&out);
    }
  }

  problem_of(&p, 2, 3, NULL, flp, Alp, lolp, uplp, senselp);
  outcome_alloc(&out, 2, 3);
  zqp_run_once(&p, &out);
  check(out.exitflag == DAQP_EXIT_OPTIMAL &&
            fabs(out.x[0] + out.x[1] - want(sollp_sum)) <= 1e-9,
        g, "an LP: x1 + x2 at its upper side 1.5");
  check(out.n_prox > 0 && out.reduced == 0, g, "an LP: proximal, not reduced");
  check(out.active[2] == 1 && out.lower[2] == 0, g,
        "an LP: its row active at the upper side");
  outcome_free(&out);
}

/* A zero row of A stores its working-set bits apart (DAQP_ZERO_ROW_SENSE):
 * an equality 0'x = 0 is in the working set, and an inequality
 * -1 <= 0'x <= 1 is not. */
static void run_zero_row(const char *g) {
  double H[4] = {1, 0, 0, 1}, f[2] = {-1, -1}, A[4] = {0, 0, 0, 0};
  double lo[4] = {-DAQP_INF, -DAQP_INF, 0, -1}, up[4] = {DAQP_INF, DAQP_INF, 0, 1};
  int sense[4] = {0, 0, DAQP_ACTIVE + DAQP_IMMUTABLE, 0};
  double sol[2] = {1, 1};
  zqp_problem p;
  zqp_outcome out;
  problem_of(&p, 2, 4, H, f, A, lo, up, sense);
  p.settings.eq_reduction = DAQP_EQ_REDUCTION_OFF;
  outcome_alloc(&out, 2, 4);
  zqp_run_once(&p, &out);
  check(out.exitflag == DAQP_EXIT_OPTIMAL &&
            max_abs_diff(out.x, sol, 2) <= want(1e-12),
        g, "zero rows: x");
  check(out.active[0] == 0 && out.active[1] == 0, g, "zero rows: no bound active");
  check(out.active[2] == 1, g, "a zero-row equality is in the working set");
  check(out.active[3] == 0, g, "a zero-row inequality is not");
  outcome_free(&out);
}

static int test_run(void) {
  const char *g = "run";
  int start = failures, c, k, checked = 0;
  zqp_rng rng;
  zqp_rng_seed(&rng, 20261227);
  for (c = 0; c < N_OF(run_configs); c++) {
    for (k = 0; k < run_configs[c].count; k++) {
      zqp_test_qp t;
      const config *cf = &run_configs[c];
      if (zqp_generate_qp(&rng, cf->n, cf->m, cf->ms, cf->n_active, cf->n_eq,
                          cf->kappa, &t) != 0) {
        check(0, g, "zqp_generate_qp() refused its arguments");
        continue;
      }
      run_generated(g, &t, k % 2 ? DAQP_EQ_REDUCTION_ON : DAQP_EQ_REDUCTION_OFF,
                    &checked);
      zqp_free_test_qp(&t);
    }
  }
  run_refused(g);
  run_reduced(g);
  run_zero_row(g);
  printf("%s %s: %d generated problems at their known solution and as"
         " daqp_quadprog(); refused setups, elimination, n_prox, zero rows\n",
         verdict(start), g, checked);
  return failures - start;
}

/* --- scale ----------------------------------------------------------------- */

/* zqp_scale_costs() on an LP of two variables whose larger cost is `big`
 * (the other is -big / 2): the exponent, f and the settings it leaves. */
static void scale_case(const char *g, double big, int is_qp, int k_want,
                       const char *what) {
  double H[4] = {1, 0, 0, 1};
  double f[2], f0[2];
  zqp_problem p;
  char msg[160];
  f0[0] = big;
  f0[1] = -big / 2;
  memcpy(f, f0, sizeof(f));
  problem_of(&p, 2, 2, is_qp ? H : NULL, f, NULL, NULL, NULL, NULL);
  p.user_fval_bound = 3;
  p.user_abs_subopt = 0.25;
  p.settings.fval_bound = -7; /* overwritten from the caller's */
  p.settings.abs_subopt = -7;
  zqp_scale_costs(&p);
  snprintf(msg, sizeof(msg), "%s: exponent %d, not %d", what, p.f_exp, k_want);
  check(p.f_exp == (perturb ? k_want + 1 : k_want), g, msg);
  snprintf(msg, sizeof(msg), "%s: f is the caller's times 2^%d", what, k_want);
  check(f[0] == ldexp(f0[0], k_want) && f[1] == ldexp(f0[1], k_want) &&
            ldexp(f[0], -k_want) == f0[0] && ldexp(f[1], -k_want) == f0[1],
        g, msg);
  snprintf(msg, sizeof(msg), "%s: fval_bound and abs_subopt times 2^%d", what,
           k_want);
  check(p.settings.fval_bound == ldexp(3, k_want) &&
            p.settings.abs_subopt == ldexp(0.25, k_want),
        g, msg);
  if (k_want > 0) {
    int e;
    const double m = frexp(fabs(f[0]), &e);
    /* Scaled, the largest cost is in [1, 2), unless the cap stopped it. */
    snprintf(msg, sizeof(msg), "%s: max|f| in [1, 2) once scaled", what);
    check(k_want == ZQP_MAX_F_EXP || (m >= 0.5 && e == 1), g, msg);
  }
}

static int test_scale(void) {
  const char *g = "scale";
  int start = failures;
  zqp_problem p;
  double zero[2] = {0, 0};
  scale_case(g, 1 - DBL_EPSILON / 2, 0, 1, "1 - 2^-53");
  scale_case(g, 1, 0, 0, "1");
  scale_case(g, 1 + DBL_EPSILON, 0, 0, "1 + 2^-52");
  scale_case(g, 0.5, 0, 1, "0.5");
  scale_case(g, 0.4, 0, 2, "0.4");
  scale_case(g, 3e-7, 0, 22, "3e-7");
  scale_case(g, -3e-7, 0, 22, "-3e-7, the larger cost negative");
  scale_case(g, ldexp(1, -1022), 0, 1022, "2^-1022");
  scale_case(g, ldexp(1, -1023), 0, 1023, "2^-1023");
  scale_case(g, ldexp(1, -1024), 0, ZQP_MAX_F_EXP, "2^-1024, capped");
  scale_case(g, ldexp(1, -1074), 0, ZQP_MAX_F_EXP, "2^-1074, capped");
  scale_case(g, 3e-7, 1, 0, "a QP's costs, never");
  /* f = 0: every feasible point is optimal, and nothing is scaled. */
  problem_of(&p, 2, 2, NULL, zero, NULL, NULL, NULL, NULL);
  p.user_fval_bound = 3;
  p.user_abs_subopt = 0.25;
  zqp_scale_costs(&p);
  check(p.f_exp == 0 && zero[0] == 0 && zero[1] == 0 &&
            p.settings.fval_bound == want(3) && p.settings.abs_subopt == 0.25,
        g, "f = 0 is not scaled");
  printf("%s %s: the exponent, f and the settings at the threshold and the"
         " cap\n",
         verdict(start), g);
  return failures - start;
}

/* --- stationarity -------------------------------------------------------- */

static int test_stationarity(void) {
  const char *g = "stationarity";
  int start = failures;
  /* n = 2, one row. H x = (2, 3), f = (-1, 4), the bounds' lam = (0.5, 0)
   * and the row's 0.25 on A = (2, -4): g = (2 - 1 + 0.5 + 0.5, 3 + 4 + 0
   * - 1) = (2, 6). The largest term summed is |f_2| = 4. So rho = 6 / 4. */
  double H[4] = {2, 0, 0, 1}, f[2] = {-1, 4}, A[2] = {2, -4};
  double x[2] = {1, 3}, lam[3] = {0.5, 0, 0.25}, gw[2];
  double lam0[3] = {0.5, 0, 0}, xz[2] = {0, 0}, lz[3] = {0, 0, 0}, fz[2] = {0, 0};
  double xinf[2] = {DBL_MAX, DBL_MAX};
  double rho;
  zqp_problem p;
  problem_of(&p, 2, 3, H, f, A, NULL, NULL, NULL);
  rho = zqp_relative_stationarity(&p, x, lam, gw);
  check(fabs(rho - want(6.0 / 4.0)) <= 1e-15, g, "a QP's rho, by hand");
  check(gw[0] == 2 && gw[1] == 6, g, "a QP's gradient, by hand");
  /* The row's multiplier 0: g = (2 - 1 + 0.5, 3 + 4) = (1.5, 7); the
   * largest term is still 4. */
  rho = zqp_relative_stationarity(&p, x, lam0, gw);
  check(fabs(rho - 7.0 / 4.0) <= 1e-15 && gw[0] == 1.5 && gw[1] == 7, g,
        "a row with multiplier 0 adds nothing");
  /* An LP, H = NULL: g = f + lam + A' y = (-1 + 0.5 + 0.5, 4 - 1) = (0, 3),
   * the largest term |f_2| = 4. */
  p.H = NULL;
  rho = zqp_relative_stationarity(&p, x, lam, gw);
  check(fabs(rho - 3.0 / 4.0) <= 1e-15 && gw[0] == 0 && gw[1] == 3, g,
        "an LP's rho, by hand");
  /* The largest term is A's: A = (2, -400), y = 0.25, so A' y = (0.5, -100)
   * and g = (2 - 1 + 0.5 + 0.5, 3 + 4 - 100) = (2, -93), over 100. */
  {
    double A2[2] = {2, -400};
    p.H = H;
    p.A = A2;
    rho = zqp_relative_stationarity(&p, x, lam, gw);
    check(fabs(rho - 93.0 / 100.0) <= 1e-15, g, "the largest term is A's");
    p.A = A;
  }
  /* The largest term is H's: H = diag(200, 1), H x = (200, 3), g = (200 -
   * 1 + 0.5 + 0.5, 6) over 200. */
  {
    double H2[4] = {200, 0, 0, 1};
    p.H = H2;
    rho = zqp_relative_stationarity(&p, x, lam, gw);
    check(fabs(rho - 200.0 / 200.0) <= 1e-15 && gw[0] == 200, g,
          "the largest term is H's");
    p.H = H;
  }
  /* The largest term is a bound's multiplier: lam_1 = -10, g = (2 - 1 - 10
   * + 0.5, 6) = (-8.5, 6) over 10. */
  {
    double lam2[3] = {-10, 0, 0.25};
    rho = zqp_relative_stationarity(&p, x, lam2, gw);
    check(fabs(rho - 8.5 / 10.0) <= 1e-15, g, "the largest term is lam's");
  }
  /* Two rows, A = (2 -4; 1 1) and y = (0.25, -1): A' y = (0.5 - 1, -1 - 1),
   * so g = (2 - 1 + 0.5 - 0.5, 3 + 4 - 2) = (1, 5), over |f_2| = 4. */
  {
    double A2[4] = {2, -4, 1, 1}, lam2[4] = {0.5, 0, 0.25, -1};
    zqp_problem q;
    problem_of(&q, 2, 4, H, f, A2, NULL, NULL, NULL);
    rho = zqp_relative_stationarity(&q, x, lam2, gw);
    check(fabs(rho - 5.0 / 4.0) <= 1e-15 && gw[0] == 1 && gw[1] == 5, g,
          "two rows, by hand");
  }
  /* Every term 0. */
  p.f = fz;
  rho = zqp_relative_stationarity(&p, xz, lz, gw);
  check(rho == 0, g, "every term 0 is 0");
  /* Non-finite: H x overflows. */
  p.f = f;
  rho = zqp_relative_stationarity(&p, xinf, lam, gw);
  check(isnan(rho), g, "an overflow is NaN, which fails the check");
  printf("%s %s: rho on problems worked out by hand\n", verdict(start), g);
  return failures - start;
}

/* --- polish ---------------------------------------------------------------- */

/* zqp_polish() of `out` for `p`, with its work arrays sized as asked. */
static int polish(const zqp_problem *p, zqp_outcome *out) {
  const double w = zqp_polish_work_size(p, out), iw = zqp_polish_iwork_size(p, out);
  double *work = malloc((size_t)w * sizeof(double));
  int *iwork = malloc((size_t)iw * sizeof(int));
  int kept;
  /* Filled with what would poison an unwritten read. */
  size_t i;
  for (i = 0; i < (size_t)w; i++) work[i] = NAN;
  for (i = 0; i < (size_t)iw; i++) iwork[i] = -1;
  kept = zqp_polish(p, out, work, iwork);
  free(work);
  free(iwork);
  return kept;
}

/* The outcome DAQP would have left at the known solution of `t`, its
 * working set the active set, moved by `dx` and `dlam`. */
static void outcome_near(const zqp_test_qp *t, zqp_outcome *out, double dx,
                         double dlam) {
  int i;
  outcome_alloc(out, t->n, t->m);
  out->polished = 0;
  for (i = 0; i < t->n; i++) out->x[i] = t->x[i] + dx * (i % 3 - 1);
  for (i = 0; i < t->m; i++) {
    out->active[i] = t->sense[i] != 0 || t->lam[i] != 0;
    out->lower[i] = t->lam[i] < 0;
    out->lam[i] = out->active[i] ? t->lam[i] + dlam : 0;
  }
}

static int test_polish(void) {
  const char *g = "polish";
  int start = failures, k, count = 0;
  zqp_rng rng;
  zqp_problem p;
  zqp_outcome out;
  char msg[160];

  /* The work sizes: k unknowns (free variables and active rows), k^2 + 3k +
   * 2n + 2m + 1 doubles and 3k + 1 ints. n = 3, m = 5: bound 0 active, row
   * 4 active, so k = 2 + 1 = 3. */
  {
    int active[5] = {1, 0, 0, 0, 1};
    double H[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    problem_of(&p, 3, 5, H, NULL, NULL, NULL, NULL, NULL);
    memset(&out, 0, sizeof(out));
    out.active = active;
    check(zqp_polish_work_size(&p, &out) == want(9 + 9 + 6 + 10 + 1) &&
              zqp_polish_iwork_size(&p, &out) == 10,
          g, "the work sizes");
  }

  /* Generated problems: from a point and multipliers moved off the known
   * ones, with the known working set, polish is kept and lands on the
   * known solution and multipliers. */
  zqp_rng_seed(&rng, 20261229);
  for (k = 0; k < 40; k++) {
    zqp_test_qp t;
    const int n_eq = k % 4 == 3 ? 2 : 0;
    double sx, sl;
    if (zqp_generate_qp(&rng, 6 + k % 5, 14, 6 + k % 5, 4, n_eq, 10, &t) != 0) {
      check(0, g, "zqp_generate_qp() refused its arguments");
      continue;
    }
    problem_of(&p, t.n, t.m, t.H, t.f, t.A, t.blower, t.bupper, t.sense);
    outcome_near(&t, &out, 1e-5, 1e-5);
    sx = 1 + max_abs(t.x, t.n);
    sl = 1 + max_abs(t.lam, t.m);
    snprintf(msg, sizeof(msg), "generated problem %d: kept", k);
    check(polish(&p, &out) == 1 && out.polished == 1, g, msg);
    snprintf(msg, sizeof(msg),
             "generated problem %d: x and multipliers are the known ones", k);
    check(max_abs_diff(out.x, t.x, t.n) / sx <= want(1e-12) &&
              max_abs_diff(out.lam, t.lam, t.m) / sl <= 1e-10,
          g, msg);
    outcome_free(&out);
    zqp_free_test_qp(&t);
    count++;
  }

  /* A point already exact is kept, unchanged: the residual is no larger. */
  {
    double H[1] = {1}, f[1] = {-1}, lo[1] = {-5}, up[1] = {5};
    int sense[1] = {0};
    problem_of(&p, 1, 1, H, f, NULL, lo, up, sense);
    outcome_alloc(&out, 1, 1);
    out.polished = 0;
    out.x[0] = 1;
    out.lam[0] = 0;
    out.active[0] = 0;
    out.lower[0] = 0;
    check(polish(&p, &out) == 1 && out.x[0] == want(1) && out.lam[0] == 0, g,
          "an exact point is kept as it is");
    outcome_free(&out);
  }

  /* H singular, rank 1: 1/2 (x1 + x2)^2 - 2 (x1 + x2), whose optima are
   * x1 + x2 = 2. The pivot is the first column's; the direction without a
   * pivot is left where DAQP put it. */
  {
    double H[4] = {1, 1, 1, 1}, f[2] = {-2, -2}, lo[2] = {-10, -10},
           up[2] = {10, 10};
    int sense[2] = {0, 0};
    problem_of(&p, 2, 2, H, f, NULL, lo, up, sense);
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = 1.5;
    out.x[1] = 0.4;
    out.lam[0] = out.lam[1] = 0;
    out.active[0] = out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == 1, g, "a singular H: kept");
    check(fabs(out.x[0] + out.x[1] - want(2)) <= 1e-15 && out.x[1] == 0.4, g,
          "a singular H: on the optimal line, the free direction untouched");
    outcome_free(&out);
  }

  /* The refusals. 1/2 (x - c)' (x - c) with c = (2, 0) and x1 <= 1. */
  {
    double H[4] = {1, 0, 0, 1}, f[2] = {-2, 0}, lo[2] = {-5, -5}, up[2] = {1, 5};
    double inf_up[2] = {DAQP_INF, 5};
    int sense[2] = {0, 0};
    problem_of(&p, 2, 2, H, f, NULL, lo, up, sense);

    /* The bound left out of the working set: the polished point is the
     * unconstrained (2, 0), which violates x1 <= 1 by 1, where DAQP's
     * point violated nothing. Refused, and the outcome kept as it was. */
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = 1;
    out.x[1] = 0;
    out.lam[0] = out.lam[1] = 0;
    out.active[0] = out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == (perturb ? 1 : 0) && out.polished == 0 &&
              out.x[0] == 1 && out.x[1] == 0,
          g, "a polished point that violates a bound DAQP's met is refused");
    /* DAQP's point already worse: x1 = 3 violates by 2, the polished (2, 0)
     * by 1, so it is kept. */
    out.x[0] = 3;
    check(polish(&p, &out) == 1 && out.x[0] == 2 && out.x[1] == 0, g,
          "a polished point less infeasible than DAQP's is kept");
    outcome_free(&out);

    /* The bound in the working set at its upper side: x1 = 1, its
     * multiplier -(x1 - 2) = 1 > 0, on the upper side's sign: kept. At its
     * lower side, -5, the multiplier is 7, which is the wrong sign for a
     * lower side: refused. */
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = 1;
    out.x[1] = 0;
    out.lam[0] = 0.9;
    out.lam[1] = 0;
    out.active[0] = 1;
    out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == 1 && out.x[0] == 1 &&
              fabs(out.lam[0] - want(1)) <= 1e-15,
          g, "an active upper bound: kept, its multiplier from stationarity");
    out.x[0] = -5;
    out.lower[0] = 1;
    out.lam[0] = -7;
    out.polished = 0;
    check(polish(&p, &out) == 0 && out.polished == 0 && out.lam[0] == -7, g,
          "a multiplier on the wrong side's sign is refused");
    outcome_free(&out);

    /* An active side that is infinite has no point to hold. */
    p.bupper = inf_up;
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = 1;
    out.x[1] = 0;
    out.lam[0] = 1;
    out.lam[1] = 0;
    out.active[0] = 1;
    out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == 0 && out.polished == 0, g,
          "an infinite active side is refused");
    outcome_free(&out);
  }

  /* The sign tolerance, max(1e-9 x the gradient's scale, dual_tol): a
   * multiplier on the wrong side by 1e-7 is kept at DAQP's dual_tol (1e-6)
   * and refused at 1e-12, where the tolerance is 1e-9 times a scale of 1.
   * With H = 1e4 the scale is 1e4, the tolerance 1e-5: 5e-6 is kept even at
   * dual_tol 1e-12, and 2e-5 refused. 1/2 h x^2 + f x with x <= 1 active
   * at its upper side has the multiplier -(h + f). */
  {
    const struct {
      double h, wrong, dual_tol;
      int kept;
    } cases[] = {
        {1, 1e-7, 1e-6, 1},  {1, 1e-7, 1e-12, 0},  {1e4, 5e-6, 1e-12, 1},
        {1e4, 2e-5, 1e-12, 0}, {1, 2e-6, 1e-6, 0},
    };
    int c;
    for (c = 0; c < N_OF(cases); c++) {
      double H[1], f[1], lo[1] = {-5}, up[1] = {1};
      int sense[1] = {0};
      H[0] = cases[c].h;
      f[0] = -cases[c].h + cases[c].wrong;
      problem_of(&p, 1, 1, H, f, NULL, lo, up, sense);
      p.settings.dual_tol = cases[c].dual_tol;
      outcome_alloc(&out, 1, 1);
      out.polished = 0;
      out.x[0] = 1;
      out.lam[0] = -cases[c].wrong;
      out.active[0] = 1;
      out.lower[0] = 0;
      snprintf(msg, sizeof(msg),
               "H = %g, a multiplier wrong by %g at dual_tol %g: %s", cases[c].h,
               cases[c].wrong, cases[c].dual_tol, cases[c].kept ? "kept" : "refused");
      check(polish(&p, &out) == (perturb ? !cases[c].kept : cases[c].kept), g, msg);
      outcome_free(&out);
    }
  }

  /* Rows: min 1/2 ||x||^2 - (x1 + x2) with the row x1 + 2 x2 <= 1 active
   * and x2 >= 0 inactive. The KKT system: x + y (1, 2) = (1, 1) and
   * x1 + 2 x2 = 1 give y = 2/5 and x = (3/5, 1/5). */
  {
    double H[4] = {1, 0, 0, 1}, f[2] = {-1, -1}, A[2] = {1, 2};
    double lo[3] = {-5, 0, -DAQP_INF}, up[3] = {5, 5, 1};
    double sol[2] = {0.6, 0.2};
    int sense[3] = {0, 0, 0};
    problem_of(&p, 2, 3, H, f, A, lo, up, sense);
    outcome_alloc(&out, 2, 3);
    out.polished = 0;
    out.x[0] = 0.61;
    out.x[1] = 0.19;
    out.lam[0] = out.lam[1] = 0;
    out.lam[2] = 0.5;
    out.active[0] = out.active[1] = 0;
    out.active[2] = 1;
    out.lower[0] = out.lower[1] = out.lower[2] = 0;
    check(polish(&p, &out) == 1 && max_abs_diff(out.x, sol, 2) <= 1e-15 &&
              fabs(out.lam[2] - want(0.4)) <= 1e-15 && out.lam[0] == 0 &&
              out.lam[1] == 0,
          g, "an active row: x and its multiplier from the KKT system");
    outcome_free(&out);
  }

  /* Two active rows, whose system needs row and column swaps (its largest
   * entry, 3, is A's): min 1/2 ||x||^2 + f'x with A = (1 2 0; 0 3 1) at its
   * upper sides. Built from x* = (1/2, 1/4, 1) and y* = (1/2, 1/4): f =
   * -(x* + A'y*) = -(1, 2, 5/4) and b = A x* = (1, 7/4), every number exact
   * in binary. */
  {
    double H[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1}, f[3] = {-1, -2, -1.25};
    double A[6] = {1, 2, 0, 0, 3, 1};
    double lo[5] = {-5, -5, -5, -DAQP_INF, -DAQP_INF}, up[5] = {5, 5, 5, 1, 1.75};
    double xs[3] = {0.5, 0.25, 1}, ys[2] = {0.5, 0.25};
    int sense[5] = {0, 0, 0, 0, 0};
    int i;
    problem_of(&p, 3, 5, H, f, A, lo, up, sense);
    outcome_alloc(&out, 3, 5);
    out.polished = 0;
    for (i = 0; i < 3; i++) {
      out.x[i] = xs[i] + 1e-3 * (i + 1);
      out.lam[i] = 0;
      out.active[i] = out.lower[i] = 0;
    }
    out.lam[3] = 0.4;
    out.lam[4] = 0.3;
    out.active[3] = out.active[4] = 1;
    out.lower[3] = out.lower[4] = 0;
    check(polish(&p, &out) == 1 && max_abs_diff(out.x, xs, 3) <= want(1e-15) &&
              max_abs_diff(out.lam + 3, ys, 2) <= 1e-15,
          g, "two active rows: x* and y* from the KKT system");
    outcome_free(&out);
  }

  /* The rank tolerance: H = diag(4, 4 d), free, f = (-4, -8 d), whose
   * optimum is (1, 2). A pivot 4 d at most 1e-12 times the first, 4, is
   * none: x2 is left where DAQP put it, 0. Above, it is solved for. */
  {
    const double ds[2] = {1e-12 * (1 - 1e-6), 1e-12 * (1 + 1e-6)};
    int c;
    for (c = 0; c < 2; c++) {
      double H[4] = {4, 0, 0, 0}, f[2], lo[2] = {-5, -5}, up[2] = {5, 5};
      int sense[2] = {0, 0};
      const double x2 = c == 0 ? 0 : 2;
      H[3] = 4 * ds[c];
      f[0] = -4;
      f[1] = -8 * ds[c];
      problem_of(&p, 2, 2, H, f, NULL, lo, up, sense);
      outcome_alloc(&out, 2, 2);
      out.polished = 0;
      out.x[0] = 0.5;
      out.x[1] = 0;
      out.lam[0] = out.lam[1] = 0;
      out.active[0] = out.active[1] = 0;
      out.lower[0] = out.lower[1] = 0;
      snprintf(msg, sizeof(msg), "a pivot of %s 1e-12 times the first: x2 = %g",
               c == 0 ? "just below" : "just above", x2);
      check(polish(&p, &out) == 1 && fabs(out.x[0] - 1) <= 1e-15 &&
                fabs(out.x[1] - want(x2)) <= 1e-9,
            g, msg);
      outcome_free(&out);
    }
  }

  /* A residual polish cannot lower is refused: the LP with f = (-1, -2) and
   * the row x1 + x2 <= 1 in the working set has no multiplier y with
   * f + y (1, 1) = 0. From DAQP's y = 1.5 the relative stationarity is
   * 0.5 / 2; the step's basic solution, y = 1, makes it 1 / 2. */
  {
    double f[2] = {-1, -2}, A[2] = {1, 1}, lo[3] = {-5, -5, -DAQP_INF},
           up[3] = {5, 5, 1};
    int sense[3] = {0, 0, 0};
    problem_of(&p, 2, 3, NULL, f, A, lo, up, sense);
    outcome_alloc(&out, 2, 3);
    out.polished = 0;
    out.x[0] = out.x[1] = 0.5;
    out.lam[0] = out.lam[1] = 0;
    out.lam[2] = 1.5;
    out.active[0] = out.active[1] = 0;
    out.active[2] = 1;
    out.lower[0] = out.lower[1] = out.lower[2] = 0;
    check(polish(&p, &out) == (perturb ? 1 : 0) && out.polished == 0 &&
              out.lam[2] == 1.5,
          g, "a polished point with a larger KKT residual is refused");
    outcome_free(&out);
  }

  /* The limits themselves, in numbers exact in binary (t = 2^-20). Each is
   * kept: polish refuses only past them. */
  {
    const double t = ldexp(1, -20);
    double H1[1] = {1}, f1[1], lo1[1] = {-5}, up1[1] = {1};
    double H4[4] = {4, 0, 0, 4e-12}, f4[2] = {-4, -8e-12}, lo4[2] = {-5, -5},
           up4[2] = {5, 5};
    int sense1[1] = {0}, sense4[2] = {0, 0};
    int side;
    /* A multiplier wrong by exactly dual_tol, at an upper side (x <= 1,
     * f = -1 + t, multiplier -t) and at a lower one (x >= -1, f = 1 - t,
     * multiplier t). */
    for (side = 0; side < 2; side++) {
      f1[0] = side == 0 ? -1 + t : 1 - t;
      lo1[0] = side == 0 ? -5 : -1;
      up1[0] = side == 0 ? 1 : 5;
      problem_of(&p, 1, 1, H1, f1, NULL, lo1, up1, sense1);
      p.settings.dual_tol = t;
      outcome_alloc(&out, 1, 1);
      out.polished = 0;
      out.x[0] = side == 0 ? 1 : -1;
      out.lam[0] = side == 0 ? -t : t;
      out.active[0] = 1;
      out.lower[0] = side == 1;
      check(polish(&p, &out) == (perturb ? 0 : 1), g,
            side == 0 ? "a multiplier wrong by exactly dual_tol at an upper side"
                      : "a multiplier wrong by exactly dual_tol at a lower side");
      outcome_free(&out);
    }
    /* A polished point that violates x <= 1 by exactly primal_tol: the
     * unconstrained minimiser 1 + t, the bound left out. */
    f1[0] = -(1 + t);
    lo1[0] = -5;
    up1[0] = 1;
    problem_of(&p, 1, 1, H1, f1, NULL, lo1, up1, sense1);
    p.settings.primal_tol = t;
    outcome_alloc(&out, 1, 1);
    out.polished = 0;
    out.x[0] = 1;
    out.lam[0] = 0;
    out.active[0] = out.lower[0] = 0;
    check(polish(&p, &out) == 1 && out.x[0] == want(1 + t), g,
          "a violation of exactly primal_tol");
    outcome_free(&out);
    /* A pivot of exactly 1e-12 times the first is none. */
    problem_of(&p, 2, 2, H4, f4, NULL, lo4, up4, sense4);
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = 0.5;
    out.x[1] = 0;
    out.lam[0] = out.lam[1] = 0;
    out.active[0] = out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == 1 && out.x[0] == 1 && out.x[1] == want(0), g,
          "a pivot of exactly 1e-12 times the first is none");
    outcome_free(&out);
  }

  /* A lower bound: c = (-2, 0) and x1 >= -1 left out of the working set.
   * The polished (-2, 0) violates it by 1, where DAQP's point met it. */
  {
    double H[4] = {1, 0, 0, 1}, f[2] = {2, 0}, lo[2] = {-1, -5}, up[2] = {5, 5};
    int sense[2] = {0, 0};
    problem_of(&p, 2, 2, H, f, NULL, lo, up, sense);
    outcome_alloc(&out, 2, 2);
    out.polished = 0;
    out.x[0] = -1;
    out.x[1] = 0;
    out.lam[0] = out.lam[1] = 0;
    out.active[0] = out.active[1] = 0;
    out.lower[0] = out.lower[1] = 0;
    check(polish(&p, &out) == (perturb ? 1 : 0) && out.x[0] == -1, g,
          "a polished point that violates a lower bound DAQP's met is refused");
    outcome_free(&out);
  }

  /* The primal half of the residual: the LP of the refusal above, from a
   * point off its row by 2 (x = (0.5, 2.5)). DAQP's residual is the row's,
   * 2/3; polish meets the row and leaves stationarity at 1/2, less: kept,
   * on the row. */
  {
    double f[2] = {-1, -2}, A[2] = {1, 1}, lo[3] = {-5, -5, -DAQP_INF},
           up[3] = {5, 5, 1};
    int sense[3] = {0, 0, 0};
    problem_of(&p, 2, 3, NULL, f, A, lo, up, sense);
    outcome_alloc(&out, 2, 3);
    out.polished = 0;
    out.x[0] = 0.5;
    out.x[1] = 2.5;
    out.lam[0] = out.lam[1] = 0;
    out.lam[2] = 1.5;
    out.active[0] = out.active[1] = 0;
    out.active[2] = 1;
    out.lower[0] = out.lower[1] = out.lower[2] = 0;
    check(polish(&p, &out) == 1 &&
              fabs(out.x[0] + out.x[1] - want(1)) <= 1e-15,
          g, "a row's residual larger than the stationarity polish leaves: kept");
    outcome_free(&out);
  }

  printf("%s %s: %d generated outcomes polished to their known optima;"
         " singular H, rows, and each refusal\n",
         verdict(start), g, count);
  return failures - start;
}

/* --- model ----------------------------------------------------------------- */

/* A cold zqp_run_once() of what the model holds, against its warm solve:
 * x and multipliers to 1e-9, the exit flag. */
static int warm_is_cold(zqp_model *mdl, const char *g, const char *what) {
  zqp_problem cold = mdl->p;
  zqp_outcome warm, ref;
  char msg[160];
  int ok;
  /* A cold problem of its own: DAQP keeps nothing of it. */
  outcome_alloc(&warm, mdl->p.n, mdl->p.m);
  outcome_alloc(&ref, mdl->p.n, mdl->p.m);
  zqp_model_solve(mdl, &warm);
  zqp_run_once(&cold, &ref);
  ok = warm.exitflag == ref.exitflag &&
       max_abs_diff(warm.x, ref.x, mdl->p.n) <= want(1e-9) &&
       max_abs_diff(warm.lam, ref.lam, mdl->p.m) <= 1e-9;
  snprintf(msg, sizeof(msg), "%s: warm (%d) as cold (%d)", what, warm.exitflag,
           ref.exitflag);
  check(ok, g, msg);
  check(mdl->last_code == warm.exitflag && warm.setup_flag == 1 &&
            warm.setup_time == 0,
        g, "a warm solve's flags");
  outcome_free(&warm);
  outcome_free(&ref);
  return ok;
}

static zqp_model *model_from(const zqp_test_qp *t, const char *g) {
  zqp_problem src;
  zqp_model *mdl = zqp_model_alloc();
  problem_of(&src, t->n, t->m, t->H, t->f, t->A, t->blower, t->bupper, t->sense);
  if (!check(mdl != NULL && zqp_model_init(mdl, &src), g, "a model is made"))
    return mdl;
  check(zqp_model_setup(mdl, NULL) >= 0 && mdl->ready == 1, g, "set up");
  return mdl;
}

static int test_model(void) {
  const char *g = "model";
  int start = failures, k, count = 0;
  int warm_starts = 0, warm_iterations = 0, cold_iterations = 0;
  zqp_rng rng;
  char msg[160];

  zqp_rng_seed(&rng, 20261230);
  for (k = 0; k < 20; k++) {
    zqp_test_qp t;
    zqp_model *mdl;
    int i, solves;
    if (zqp_generate_qp(&rng, 8, 20, 8, 5, k % 2 ? 2 : 0, 10, &t) != 0) {
      check(0, g, "zqp_generate_qp() refused its arguments");
      continue;
    }
    mdl = model_from(&t, g);
    if (mdl == NULL || !mdl->ready) {
      zqp_model_free(mdl);
      zqp_free_test_qp(&t);
      continue;
    }
    /* Its arrays are its own: the source changed after the copy changes
     * nothing the model solves. */
    for (i = 0; i < t.n; i++) t.f[i] += 100;
    check(mdl->p.f != t.f && mdl->p.H != t.H && mdl->p.A != t.A &&
              mdl->p.blower != t.blower && mdl->p.sense != t.sense,
          g, "the model's arrays are copies");
    check(mdl->lp == 0, g, "a QP model is not an LP");
    warm_is_cold(mdl, g, "first solve");
    /* f: DAQP_UPDATE_v. */
    for (i = 0; i < t.n; i++) mdl->p.f[i] += 0.1 * (i % 3 - 1);
    check(zqp_model_update(mdl, DAQP_UPDATE_v) >= 0, g, "update f");
    warm_is_cold(mdl, g, "after f");
    /* The bounds' and the rows' inequality sides: DAQP_UPDATE_d. */
    for (i = 0; i < t.m; i++)
      if (mdl->p.sense[i] == 0) {
        mdl->p.bupper[i] += 0.05;
        mdl->p.blower[i] -= 0.05;
      }
    check(zqp_model_update(mdl, DAQP_UPDATE_d) >= 0, g, "update the sides");
    warm_is_cold(mdl, g, "after the sides");
    /* H, scaled by 2: DAQP_UPDATE_Rinv, with DAQP_UPDATE_sense added. */
    for (i = 0; i < t.n * t.n; i++) mdl->p.H[i] *= 2;
    check(zqp_model_update(mdl, DAQP_UPDATE_Rinv) >= 0, g, "update H");
    warm_is_cold(mdl, g, "after H");
    /* A: DAQP_UPDATE_M. */
    for (i = 0; i < (t.m - t.n) * t.n; i++) mdl->p.A[i] *= 1.1;
    check(zqp_model_update(mdl, DAQP_UPDATE_M) >= 0, g, "update A");
    warm_is_cold(mdl, g, "after A");
    /* H and f both doubled: the same solution, so a warm start from the
     * last working set (D12: the problem's sense is the workspace's) needs
     * at most one iteration, where a cold solve needs one per active
     * constraint. Counted over the models and asserted after the loop:
     * on a degenerate problem the last working set may not be one DAQP
     * can restart from. */
    {
      zqp_problem cold;
      zqp_outcome warm, ref;
      for (i = 0; i < t.n * t.n; i++) mdl->p.H[i] *= 2;
      for (i = 0; i < t.n; i++) mdl->p.f[i] *= 2;
      check(zqp_model_update(mdl, DAQP_UPDATE_Rinv | DAQP_UPDATE_v) >= 0, g,
            "update H and f");
      outcome_alloc(&warm, t.n, t.m);
      outcome_alloc(&ref, t.n, t.m);
      zqp_model_solve(mdl, &warm);
      cold = mdl->p;
      zqp_run_once(&cold, &ref);
      check(warm.exitflag == ref.exitflag &&
                max_abs_diff(warm.x, ref.x, t.n) <= 1e-9,
            g, "H and f doubled: warm as cold");
      warm_starts += warm.iterations <= 1;
      warm_iterations += warm.iterations;
      cold_iterations += ref.iterations;
      outcome_free(&warm);
      outcome_free(&ref);
    }
    solves = mdl->solves;
    check(solves == 6, g, "six solves counted");
    zqp_model_free(mdl);
    zqp_free_test_qp(&t);
    count++;
  }

  snprintf(msg, sizeof(msg),
           "H and f doubled: %d of %d warm solves in at most one iteration;"
           " %d iterations warm, %d cold",
           warm_starts, count, warm_iterations, cold_iterations);
  check(warm_starts >= (perturb ? count + 1 : count * 3 / 4) &&
            4 * warm_iterations < cold_iterations,
        g, msg);

  /* A setup DAQP refuses: 0'x = 1. The model is made, not ready; its solve
   * redoes the setup and reports the flag; an update that makes the row
   * 0'x = 0 sets it up, and it solves to the unconstrained minimiser. */
  {
    double H[1] = {1}, f[1] = {-1}, A[1] = {0}, lo[2] = {-DAQP_INF, 1},
           up[2] = {DAQP_INF, 1};
    int sense[2] = {0, DAQP_ACTIVE + DAQP_IMMUTABLE};
    zqp_problem src;
    zqp_outcome out;
    zqp_model *mdl = zqp_model_alloc();
    problem_of(&src, 1, 2, H, f, A, lo, up, sense);
    if (check(mdl != NULL && zqp_model_init(mdl, &src), g, "made")) {
      check(zqp_model_setup(mdl, NULL) == DAQP_EXIT_INFEASIBLE && mdl->ready == 0,
            g, "0'x = 1: the setup is refused, the model not ready");
      outcome_alloc(&out, 1, 2);
      zqp_model_solve(mdl, &out);
      check(out.exitflag == DAQP_EXIT_INFEASIBLE &&
                out.setup_flag == DAQP_EXIT_INFEASIBLE && out.iterations == 0 &&
                out.nodes == 0 && out.n_prox == 0 && out.reduced == 0 &&
                out.solve_time == 0,
            g, "0'x = 1: the solve reports the refused setup");
      check(mdl->solves == 1 && mdl->last_code == DAQP_EXIT_INFEASIBLE &&
                mdl->ready == 0,
            g, "0'x = 1: counted, still not ready");
      outcome_free(&out);
      mdl->p.blower[1] = mdl->p.bupper[1] = 0;
      check(zqp_model_update(mdl, DAQP_UPDATE_d) >= 0 && mdl->ready == 1, g,
            "0'x = 0: an update sets the model up");
      outcome_alloc(&out, 1, 2);
      zqp_model_solve(mdl, &out);
      check(out.exitflag == DAQP_EXIT_OPTIMAL && out.x[0] == want(1) &&
                mdl->solves == 2,
            g, "0'x = 0: solved");
      outcome_free(&out);
    }
    zqp_model_free(mdl);
  }

  /* A model whose setup DAQP refused is set up again by its solve: the
   * sides fixed directly, without an update. */
  {
    double H[1] = {1}, f[1] = {-1}, A[1] = {0}, lo[2] = {-DAQP_INF, 1},
           up[2] = {DAQP_INF, 1};
    int sense[2] = {0, DAQP_ACTIVE + DAQP_IMMUTABLE};
    zqp_problem src;
    zqp_outcome out;
    zqp_model *mdl = zqp_model_alloc();
    problem_of(&src, 1, 2, H, f, A, lo, up, sense);
    if (check(mdl != NULL && zqp_model_init(mdl, &src), g, "made")) {
      zqp_model_setup(mdl, NULL);
      mdl->p.blower[1] = mdl->p.bupper[1] = 0;
      outcome_alloc(&out, 1, 2);
      zqp_model_solve(mdl, &out);
      check(out.exitflag == DAQP_EXIT_OPTIMAL && out.setup_flag >= 0 &&
                out.x[0] == 1 && mdl->ready == 1,
            g, "a solve sets up a model that was not ready");
      outcome_free(&out);
    }
    zqp_model_free(mdl);
  }

  /* An LP model: lp is 1, H is NULL. */
  {
    double f[2] = {-1, -1}, A[2] = {1, 1}, lo[3] = {0, 0, -DAQP_INF},
           up[3] = {1, 1, 1.5};
    int sense[3] = {0, 0, 0};
    zqp_problem src;
    zqp_model *mdl = zqp_model_alloc();
    problem_of(&src, 2, 3, NULL, f, A, lo, up, sense);
    if (check(mdl != NULL && zqp_model_init(mdl, &src), g, "an LP model")) {
      check(mdl->lp == 1 && mdl->p.H == NULL, g, "an LP model has no H");
      check(zqp_model_setup(mdl, NULL) >= 0, g, "an LP model is set up");
      warm_is_cold(mdl, g, "an LP model");
    }
    zqp_model_free(mdl);
  }

  /* Each allocation failed in turn (zqp_model_fail_alloc()): the model,
   * then H, f, A, the sides and the sense, seven for this problem. Each
   * failure is reported, and zqp_model_free() frees what was made, which
   * the sanitizers' build (make sanitize) checks for leaks; the eighth
   * fails nothing. The hook arms only the next model. */
  {
    double H[4] = {1, 0, 0, 1}, f[2] = {-1, -1}, A[2] = {1, 1},
           lo[3] = {0, 0, -1}, up[3] = {2, 2, 3};
    int sense[3] = {0, 0, 0};
    zqp_problem src;
    int fail_at;
    problem_of(&src, 2, 3, H, f, A, lo, up, sense);
    for (fail_at = 1; fail_at <= 8; fail_at++) {
      zqp_model *mdl, *next;
      int made;
      zqp_model_fail_alloc(fail_at);
      mdl = zqp_model_alloc();
      made = mdl != NULL && zqp_model_init(mdl, &src);
      if (fail_at <= 7) {
        char amsg[96];
        snprintf(amsg, sizeof(amsg), "allocation %d fails", fail_at);
        check(made == (perturb ? 1 : 0), g, amsg);
        check((fail_at == 1) == (mdl == NULL), g,
              "the first allocation is the model's");
      } else {
        check(made && zqp_model_setup(mdl, NULL) >= 0, g,
              "an eighth allocation fails nothing");
        if (made) warm_is_cold(mdl, g, "after the allocations");
      }
      zqp_model_free(mdl);
      next = zqp_model_alloc();
      check(next != NULL && zqp_model_init(next, &src), g,
            "the next model is not armed");
      zqp_model_free(next);
    }
    zqp_model_fail_alloc(0);
  }

  zqp_model_free(NULL);
  printf("%s %s: %d models warm as cold after updates of each kind; refused"
         " setups redone; each allocation failed\n",
         verdict(start), g, count);
  return failures - start;
}

int main(int argc, char **argv) {
  int i, groups_failed = 0, groups = 0;
  for (i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--perturb") == 0) {
      perturb = 1;
    } else {
      fprintf(stderr, "usage: zqp-test [--perturb]\n");
      return 2;
    }
  }
  if (perturb) printf("(--perturb: every oracle moved; every group must fail)\n");
  groups++, groups_failed += test_run() > 0;
  groups++, groups_failed += test_scale() > 0;
  groups++, groups_failed += test_stationarity() > 0;
  groups++, groups_failed += test_polish() > 0;
  groups++, groups_failed += test_model() > 0;
  if (perturb) {
    printf("%s canary: %d of %d groups saw their oracle move\n",
           groups_failed == groups ? "ok  " : "FAIL", groups_failed, groups);
    return groups_failed == groups ? 0 : 1;
  }
  printf("%s %d of %d groups passed\n", groups_failed == 0 ? "ok  " : "FAIL",
         groups - groups_failed, groups);
  return groups_failed == 0 ? 0 : 1;
}
