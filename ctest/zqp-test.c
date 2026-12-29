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
 *   scale       zqp_form_costs() (D23) at the edges of its threshold and
 *               of its exponent, against ldexp() and frexp() by hand;
 *               zqp_form_eta() (zuqp#42) either side of max|f| = 1, with
 *               the caller's eta_prox and dual_tol, and at its floor;
 *               zqp_form_prox() (zuqp#50) either side of ZQP_PROX_RATIO,
 *               with the bounds, and the problems and settings it leaves.
 *   stationarity  zqp_relative_stationarity() on problems worked out by
 *               hand; zqp_kkt_passes() either side of ZQP_KKT_TOL, and of
 *               ZQP_BNB_TOL for a branch and bound's leaf (zuqp#40).
 *   polish      zqp_polish() (D20) on outcomes made up around known
 *               optima: kept and exact, and each of its refusals.
 *   model       zqp_model_*(): a model's solves against a cold
 *               zqp_run_once() of the problem it holds, after updates of
 *               each kind; a setup DAQP refuses, then redone; its arrays its
 *               own; and each of its allocations failed in turn
 *               (zqp_model_fail_alloc()).
 *   binary      exact regularisation and the re-solve check (zuqp#35, D18
 *               as amended): reg, H, f, the constant and fval_bound worked
 *               out by hand; the caller's objective; the leaf
 *               zqp_fix_binaries() writes, side by side; the gap at the
 *               edges of ZQP_BNB_TOL; a leaf solved through DAQP against
 *               its optimum by hand; and a model the re-solve ran on, bit
 *               for bit as its twin that it did not run on, with its
 *               allocations failed in turn.
 *
 *   flips       the one-flip check (zuqp#40): zqp_leaf_bound(),
 *               zqp_leaf_tol() and zqp_leaf_beats() by hand, at the edges
 *               of ZQP_BNB_TOL; zqp_flip_leaf()'s leaf and its eps_prox
 *               either side of ZQP_PROX_RATIO; zqp_run_leaves() against
 *               zqp_run_once() of each leaf, a QP's with eps_prox changing
 *               between them and an LP's, and its setups' v lost.
 *
 *   alloc       zqp_daqp_allocated() (zuqp#38) on workspaces DAQP set up,
 *               each array it checks set to NULL in turn; the test hook
 *               zqp_daqp_drop_v() through zqp_run_once() and a model.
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
  p->user_eta_prox = p->settings.eta_prox;
  p->user_eps_prox = p->settings.eps_prox;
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

/* zuqp#56: min 1/2 x1^2 - 0.3 x0, x0 fixed at 1 (lower = upper, sent as
 * DAQP_ACTIVE + DAQP_IMMUTABLE, as zqp_pack.c sends it), x1 in [-3, 3]. H
 * does not curve x0, and its cost pushes it off its side: DAQP v0.12.1
 * returns DAQP_EXIT_UNBOUNDED on the first solve, and zqp_daqp_solve()'s
 * second solve reaches (1, 0). One-shot and through a model. */
static void run_fixed_uncurved(const char *g) {
  double H[4] = {0, 0, 0, 1}, f[2] = {-0.3, 0}, lo[2] = {1, -3},
         up[2] = {1, 3};
  int sense[2] = {DAQP_ACTIVE + DAQP_IMMUTABLE, 0};
  const double x_want[2] = {1, 0};
  zqp_problem p;
  zqp_outcome out;
  zqp_model *mdl;
  char msg[160];
  problem_of(&p, 2, 2, H, f, NULL, lo, up, sense);
  outcome_alloc(&out, 2, 2);
  zqp_run_once(&p, &out);
  snprintf(msg, sizeof(msg),
           "a fixed variable without curvature: flag %d, x (%g, %g)",
           out.exitflag, out.x[0], out.x[1]);
  check(out.exitflag == DAQP_EXIT_OPTIMAL &&
            max_abs_diff(out.x, x_want, 2) <= want(1e-9),
        g, msg);
  mdl = zqp_model_alloc();
  if (check(mdl != NULL && zqp_model_init(mdl, &p) &&
                zqp_model_setup(mdl, NULL) >= 0,
            g, "a fixed variable without curvature: a model is set up")) {
    zqp_model_solve(mdl, &out);
    snprintf(msg, sizeof(msg),
             "a fixed variable without curvature, a model: flag %d, x (%g, "
             "%g)",
             out.exitflag, out.x[0], out.x[1]);
    check(out.exitflag == DAQP_EXIT_OPTIMAL &&
              max_abs_diff(out.x, x_want, 2) <= 1e-9,
          g, msg);
  }
  zqp_model_free(mdl);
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
  run_fixed_uncurved(g);
  printf("%s %s: %d generated problems at their known solution and as"
         " daqp_quadprog(); refused setups, elimination, n_prox, zero rows\n",
         verdict(start), g, checked);
  return failures - start;
}

/* --- scale ----------------------------------------------------------------- */

/* zqp_form_costs() on an LP of two variables whose larger cost is `big`
 * (the other is -big / 2): the exponent, f and the settings it leaves. */
static void scale_case(const char *g, double big, int is_qp, int k_want,
                       const char *what) {
  double H[4] = {1, 0, 0, 1};
  double lo[2] = {-DAQP_INF, -DAQP_INF}, up[2] = {DAQP_INF, DAQP_INF};
  double f[2], f0[2];
  zqp_problem p;
  char msg[160];
  f0[0] = big;
  f0[1] = -big / 2;
  memcpy(f, f0, sizeof(f));
  problem_of(&p, 2, 2, is_qp ? H : NULL, f, NULL, lo, up, NULL);
  p.user_fval_bound = 3;
  p.user_abs_subopt = 0.25;
  p.settings.fval_bound = -7; /* overwritten from the caller's */
  p.settings.abs_subopt = -7;
  zqp_form_costs(&p);
  snprintf(msg, sizeof(msg), "%s: exponent %d, not %d", what, p.f_exp, k_want);
  check(p.f_exp == (perturb ? k_want + 1 : k_want), g, msg);
  snprintf(msg, sizeof(msg), "%s: f is the caller's times 2^%d", what, k_want);
  check(f[0] == ldexp(f0[0], k_want) && f[1] == ldexp(f0[1], k_want) &&
            ldexp(f[0], -k_want) == f0[0] && ldexp(f[1], -k_want) == f0[1],
        g, msg);
  snprintf(msg, sizeof(msg),
           "%s: no fval_bound for DAQP (zuqp#59), abs_subopt times 2^%d", what,
           k_want);
  check(p.settings.fval_bound == HUGE_VAL &&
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

/* zqp_form_eta() (zuqp#42) on min 1/2 h x0^2 + f'x over the box
 * [-b, b]^2 (b = 0: no bounds), costs (big, -big / 2), the caller's eta_prox
 * `user` and dual_tol `dtol`: the eta_prox it leaves, against `eta` by
 * hand. */
static void eta_case(const char *g, int is_qp, double h, double b,
                     double big, double user, double dtol, double eta,
                     const char *what) {
  double H[4] = {0, 0, 0, 0}, f[2], lo[2], up[2];
  zqp_problem p;
  char msg[160];
  H[0] = h;
  f[0] = big;
  f[1] = -big / 2;
  lo[0] = lo[1] = b > 0 ? -b : -DAQP_INF;
  up[0] = up[1] = b > 0 ? b : DAQP_INF;
  problem_of(&p, 2, 2, is_qp ? H : NULL, f, NULL, lo, up, NULL);
  p.settings.dual_tol = dtol;
  p.user_eta_prox = user;
  p.settings.eta_prox = -7; /* overwritten from the caller's */
  zqp_form_eta(&p);
  snprintf(msg, sizeof(msg), "%s: eta_prox %.17g, not %.17g", what,
           p.settings.eta_prox, eta);
  check(p.settings.eta_prox == want(eta), g, msg);
}

static void test_eta(const char *g) {
  const double d = DAQP_DEFAULT_DUAL_TOL;
  /* max|f| either side of 1: relative below, DAQP's automatic eta from 1. */
  eta_case(g, 1, 2, 10, 1 - DBL_EPSILON / 2, -1, d,
           1e-6 * (1 - DBL_EPSILON / 2), "max|f| 1 - 2^-53");
  eta_case(g, 1, 2, 10, 1, -1, d, -1, "max|f| 1");
  eta_case(g, 1, 2, 10, -3e-7, -1, d, 1e-6 * 3e-7, "max|f| 3e-7");
  /* An eta the caller set, an LP (scaled instead) and f = 0 are left. */
  eta_case(g, 1, 2, 10, 3e-7, 1e-6, d, 1e-6, "a set eta_prox");
  eta_case(g, 1, 2, 10, 3e-7, 0, d, 0, "eta_prox 0, set");
  eta_case(g, 0, 2, 10, 3e-7, -1, d, -1, "an LP");
  eta_case(g, 1, 2, 10, 0, -1, d, -1, "f = 0");
  /* DAQP's rule for a dual_tol the caller set: 0.1 dual_tol when smaller. */
  eta_case(g, 1, 2, 10, 3e-7, -1, 1e-9, 0.1 * 1e-9 * 3e-7, "dual_tol 1e-9");
  eta_case(g, 1, 2, 10, 3e-7, -1, 1e-3, 1e-6 * 3e-7, "dual_tol 1e-3");
  /* The floor: 1e-10 max|H_jj| max(1, largest finite |bound|). */
  eta_case(g, 1, 2, 10, 1e-300, -1, d, 1e-6 * (ZQP_ETA_FLOOR * 2 * 10),
           "costs 1e-300, the floor with the bounds");
  eta_case(g, 1, 2, 0, 1e-300, -1, d, 1e-6 * (ZQP_ETA_FLOOR * 2 * 1),
           "costs 1e-300, the floor without bounds");
  eta_case(g, 1, 0.5, 0.5, 1e-300, -1, d, 1e-6 * (ZQP_ETA_FLOOR * 0.5),
           "costs 1e-300, bounds below 1 count as 1");
  eta_case(g, 1, 1e8, 1e3, 1e-300, -1, d, -1, "a floor of 10: DAQP's own");
}

/* zuqp#47: a QP whose off-diagonal entries are within zero_tol has H and f
 * scaled together by 2^k, the larger of max|H_ij| and max|f| into [1, 2),
 * with fval_bound and
 * abs_subopt; the objective is the caller's, eta is formed from the scaled
 * costs, and zqp_unscale_objective() gives back the caller's H and f to the
 * bit. H = [[2, 1], [1, 2]] 1e-11, f = -(1, 1) 1e-11: k = 36. An exactly
 * diagonal H, one whose max|H_ij| is 1, and costs of 1 are left. */
static void test_hscale(const char *g) {
  const double H0[4] = {2e-11, 1e-11, 1e-11, 2e-11}, f0[2] = {-1e-11, -1e-11};
  const double x[2] = {1.0 / 3, 1.0 / 3};
  double H[4], f[2], lo[2] = {-10, -10}, up[2] = {10, 10}, before;
  zqp_problem p;
  int i, same = 1;
  memcpy(H, H0, sizeof(H));
  memcpy(f, f0, sizeof(f));
  problem_of(&p, 2, 2, H, f, NULL, lo, up, NULL);
  before = zqp_objective(&p, x);
  p.user_fval_bound = 3e-12;
  p.user_abs_subopt = 1e-15;
  zqp_form_costs(&p);
  for (i = 0; i < 4; i++) same = same && H[i] == ldexp(H0[i], 36);
  for (i = 0; i < 2; i++) same = same && f[i] == ldexp(f0[i], 36);
  check(p.f_exp == 36 && same, g, "hscale: H and f times 2^36");
  check(p.settings.fval_bound == HUGE_VAL &&
            p.settings.abs_subopt == ldexp(1e-15, 36),
        g, "hscale: no fval_bound for DAQP, abs_subopt times 2^36");
  check(p.settings.eta_prox == DAQP_AUTO_ETA_CAP * ldexp(1e-11, 36), g,
        "hscale: eta from the scaled costs");
  check(zqp_objective(&p, x) == before, g,
        "hscale: the objective is the caller's, to the bit");
  zqp_unscale_objective(&p);
  same = p.f_exp == 0;
  for (i = 0; i < 4; i++) same = same && H[i] == H0[i];
  for (i = 0; i < 2; i++) same = same && f[i] == f0[i];
  check(same, g, "hscale: unscaled, the caller's H and f to the bit");
  /* Left: H exactly diagonal; max|H_ij| of 1. */
  H[0] = H[3] = 2e-11;
  H[1] = H[2] = 0;
  zqp_form_costs(&p);
  check(p.f_exp == 0 && H[0] == 2e-11 && f[0] == -1e-11, g,
        "hscale: an exactly diagonal H is left");
  H[0] = 1;
  H[1] = H[2] = 1e-11;
  zqp_form_costs(&p);
  check(p.f_exp == 0 && H[0] == 1 && H[1] == 1e-11, g,
        "hscale: max|H_ij| of 1 is left");
  /* Tiny H, costs of 1: f bounds k, so nothing is scaled. */
  H[0] = H[3] = 2e-11;
  f[0] = 1;
  zqp_form_costs(&p);
  check(p.f_exp == 0 && H[0] == 2e-11 && f[0] == 1, g,
        "hscale: max|f| of 1 is left");
}

/* zqp_form_prox() (zuqp#50, zuqp#52) through zqp_form_costs(), which calls
 * it last, on min 1/2 (h x0^2 + h/2 x1^2) + big x0 - big/2 x1 over the box
 * [-b, b]^2 (b = 0: x1 without an upper bound), the caller's eps_prox
 * `user`: the eps_prox it leaves, against `eps` by hand. kappa is
 * big / (h max(1, b)), and above ZQP_PROX_RATIO DAQP's automatic size is
 * made positive. H is exactly diagonal, so nothing is scaled (zuqp#47). */
static void prox_case(const char *g, int is_qp, double h, double b,
                      double big, double user, double eps, const char *what) {
  double H[4] = {0, 0, 0, 0}, f[2], lo[2], up[2];
  zqp_problem p;
  char msg[160];
  H[0] = h;
  H[3] = h / 2;
  f[0] = big;
  f[1] = -big / 2;
  lo[0] = lo[1] = b > 0 ? -b : -1;
  up[0] = b > 0 ? b : 1;
  up[1] = b > 0 ? b : DAQP_INF;
  problem_of(&p, 2, 2, is_qp ? H : NULL, f, NULL, lo, up, NULL);
  p.user_eps_prox = user;
  p.settings.eps_prox = -7; /* overwritten from the caller's */
  zqp_form_costs(&p);
  snprintf(msg, sizeof(msg), "%s: eps_prox %.17g, not %.17g", what,
           p.settings.eps_prox, eps);
  check(p.settings.eps_prox == want(eps), g, msg);
  snprintf(msg, sizeof(msg), "%s: f and H as given", what);
  check(p.f_exp == 0 && f[0] == big && (!is_qp || H[0] == h), g, msg);
}

static void test_prox(const char *g) {
  const double e = DAQP_DEFAULT_EPS_PROX; /* -1e-6, automatic */
  const double r = ZQP_PROX_RATIO;
  /* kappa either side of ZQP_PROX_RATIO, by one bit. */
  prox_case(g, 1, 1, 1, r, e, e, "kappa 1e7");
  prox_case(g, 1, 1, 1, nextafter(r, 0), e, e, "kappa below 1e7");
  prox_case(g, 1, 1, 1, nextafter(r, DAQP_INF), e, -e, "kappa above 1e7");
  prox_case(g, 1, 1, 1, -nextafter(r, DAQP_INF), e, -e,
            "kappa above 1e7, the larger cost negative");
  /* The bounds' size counts, and below 1 counts as 1; H's too. */
  prox_case(g, 1, 1, 10, 10 * r, e, e, "bounds 10, kappa 1e7");
  prox_case(g, 1, 1, 10, nextafter(10 * r, DAQP_INF), e, -e,
            "bounds 10, kappa above 1e7");
  prox_case(g, 1, 1, 0.5, nextafter(r, DAQP_INF), e, -e,
            "bounds 0.5 count as 1");
  prox_case(g, 1, 1e-12, 1, nextafter(1e-12 * r, DAQP_INF), e, -e,
            "H 1e-12, costs 1e-5");
  prox_case(g, 1, 1e-12, 1, 1, e, -e, "H 1e-12, costs 1");
  /* Left as they are: a variable without two finite bounds, an LP, H with
   * no curvature, and an eps_prox the caller set. */
  prox_case(g, 1, 1, 0, 1e300, e, e, "a variable without an upper bound");
  prox_case(g, 0, 1, 1, 1e300, e, e, "an LP");
  prox_case(g, 1, 0, 1, 1e300, e, e, "H of zeros");
  prox_case(g, 1, 1, 1, 1e300, 1e-5, 1e-5, "eps_prox 1e-5, set");
  prox_case(g, 1, 1, 1, 1e300, 0, 0, "eps_prox 0, set");
  prox_case(g, 1, 1, 1, 1e300, -1e-4, 1e-4, "automatic eps_prox of 1e-4");
  prox_case(g, 1, 1, 1, 1e300, e, -e, "costs 1e300");
}

/* zuqp#74: the eta floor and kappa read H's diagonal, not its first row or
 * column. H = diag(1, 100) has 0 off the diagonal, so a read of the first
 * column sees 1 where the diagonal's largest entry is 100; H = [[1, 50],
 * [50, 2]] has its largest entry off the diagonal. */
static void test_diagonal(const char *g) {
  char msg[160];
  {
    /* eta: 1e-6 times the floor 1e-10 max|H_jj| max(1, b), b = 10. */
    double H[4] = {1, 0, 0, 100}, f[2] = {1e-300, 0};
    double lo[2] = {-10, -10}, up[2] = {10, 10};
    zqp_problem p;
    problem_of(&p, 2, 2, H, f, NULL, lo, up, NULL);
    zqp_form_eta(&p);
    snprintf(msg, sizeof(msg), "diag(1, 100): eta_prox %.17g, not %.17g",
             p.settings.eta_prox, 1e-6 * (ZQP_ETA_FLOOR * 100 * 10));
    check(p.settings.eta_prox == want(1e-6 * (ZQP_ETA_FLOOR * 100 * 10)), g,
          msg);
    H[1] = H[2] = 50;
    H[3] = 2;
    zqp_form_eta(&p);
    snprintf(msg, sizeof(msg),
             "[[1, 50], [50, 2]]: eta_prox %.17g, not %.17g",
             p.settings.eta_prox, 1e-6 * (ZQP_ETA_FLOOR * 2 * 10));
    check(p.settings.eta_prox == want(1e-6 * (ZQP_ETA_FLOOR * 2 * 10)), g,
          msg);
  }
  {
    /* kappa = 1e9 / (100 max(1, 1)) = 1e7, at the ratio: left; one bit
     * above, made positive. The first column's 1 would put it at 1e9. */
    double H[4] = {1, 0, 0, 100}, f[2] = {1e9, -5e8};
    double lo[2] = {-1, -1}, up[2] = {1, 1};
    zqp_problem p;
    problem_of(&p, 2, 2, H, f, NULL, lo, up, NULL);
    zqp_form_costs(&p);
    snprintf(msg, sizeof(msg), "diag(1, 100), kappa 1e7: eps_prox %.17g",
             p.settings.eps_prox);
    check(p.f_exp == 0 && p.settings.eps_prox == want(DAQP_DEFAULT_EPS_PROX),
          g, msg);
    f[0] = nextafter(1e9, DAQP_INF);
    zqp_form_costs(&p);
    snprintf(msg, sizeof(msg),
             "diag(1, 100), kappa above 1e7: eps_prox %.17g",
             p.settings.eps_prox);
    check(p.settings.eps_prox == -DAQP_DEFAULT_EPS_PROX, g, msg);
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
  zqp_form_costs(&p);
  check(p.f_exp == 0 && zero[0] == 0 && zero[1] == 0 &&
            p.settings.fval_bound == want(HUGE_VAL) &&
            p.settings.abs_subopt == 0.25,
        g, "f = 0 is not scaled");
  test_eta(g);
  test_hscale(g);
  test_prox(g);
  test_diagonal(g);
  printf("%s %s: the exponent, f and the settings at the threshold and the"
         " cap; eta_prox relative to a QP's small costs; a QP's H and f"
         " scaled when DAQP would take H for diagonal; eps_prox made positive"
         " for a boxed QP whose costs dwarf H\n",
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
  /* zuqp#62: f = 0 and H x = 0 term by term, with multipliers left from a
   * warm working set: the objective is 0, its minimum, so rho is 0. */
  {
    const double lw[4] = {1, -2, 0.5, 0};
    rho = zqp_relative_stationarity(&p, xz, lw, gw);
    check(rho == want(0), g, "f = 0 and H x = 0, multipliers left: 0");
  }
  /* zuqp#67: an LP's check is per variable. f = (1e-6, 1), lam = (0, -1):
   * g = (1e-6, 0), over variable 1's own term 1e-6, is 1, where the
   * largest term of the problem made it 1e-6. Its floor, 1e-11 of the
   * largest term (1): a cost of 1e-4 times the floor, a part in 1e6 either
   * side, straddles ZQP_KKT_TOL. */
  {
    double fp[2] = {1e-6, 1}, xp[2] = {1, 0}, lp[2] = {0, -1}, gp[2];
    const double edge = ZQP_KKT_TOL * 1e-11;
    zqp_problem q;
    problem_of(&q, 2, 2, NULL, fp, NULL, NULL, NULL, NULL);
    rho = zqp_relative_stationarity(&q, xp, lp, gp);
    check(rho == want(1), g, "an LP's rho is per variable: 1e-6 over itself");
    fp[0] = edge * (1 + 1e-6);
    rho = zqp_relative_stationarity(&q, xp, lp, gp);
    check(!zqp_kkt_passes(rho, 0) == !perturb, g,
          "an LP's floor: a cost past 1e-4 of it fails");
    fp[0] = edge * (1 - 1e-6);
    rho = zqp_relative_stationarity(&q, xp, lp, gp);
    check(zqp_kkt_passes(rho, 0), g,
          "an LP's floor: a cost within 1e-4 of it passes");
  }
  /* Non-finite: H x overflows. */
  p.f = f;
  rho = zqp_relative_stationarity(&p, xinf, lam, gw);
  check(isnan(rho), g, "an overflow is NaN, which fails the check");
  /* The check's two thresholds (zuqp#40), straddled by a part in 1e6 with
   * rho from an LP worked out by hand: n = 1, f = 1, x = 1 and lam = t - 1,
   * so g = t over the largest term, |f| = 1. A solve passes up to
   * ZQP_KKT_TOL; the re-solve of a branch and bound's leaf only up to
   * ZQP_BNB_TOL. */
  {
    double f1[1] = {1}, x1[1] = {1}, l1[1], g1[1];
    const double edges[2] = {ZQP_KKT_TOL, ZQP_BNB_TOL};
    const char *who[2] = {"a solve", "a leaf"};
    char msg[160];
    zqp_problem q;
    int leaf;
    problem_of(&q, 1, 1, NULL, f1, NULL, NULL, NULL, NULL);
    for (leaf = 0; leaf < 2; leaf++) {
      const double t = edges[leaf];
      l1[0] = t * (1 + 1e-6) - 1;
      rho = zqp_relative_stationarity(&q, x1, l1, g1);
      snprintf(msg, sizeof(msg), "%s: rho past %g by a part in 1e6 fails",
               who[leaf], t);
      check(fabs(rho / t - 1 - 1e-6) < 1e-7 && !zqp_kkt_passes(rho, leaf), g,
            msg);
      l1[0] = t * (1 - 1e-6) - 1;
      rho = zqp_relative_stationarity(&q, x1, l1, g1);
      snprintf(msg, sizeof(msg), "%s: rho below %g by a part in 1e6 passes",
               who[leaf], t);
      check(fabs(rho / t - 1 + 1e-6) < 1e-7 && zqp_kkt_passes(rho, leaf), g,
            msg);
      snprintf(msg, sizeof(msg), "%s: rho at %g passes", who[leaf], t);
      check(zqp_kkt_passes(t, leaf), g, msg);
      snprintf(msg, sizeof(msg), "%s: NaN fails", who[leaf]);
      check(!zqp_kkt_passes(NAN, leaf), g, msg);
    }
    /* Between the two: a solve passes, a leaf does not. */
    check(zqp_kkt_passes(1e-6, 0) && !zqp_kkt_passes(1e-6, 1), g,
          "rho 1e-6 passes a solve and fails a leaf");
  }
  printf("%s %s: rho on problems worked out by hand, and the check's two"
         " thresholds\n",
         verdict(start), g);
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

  /* The sign tolerance, 1e-9 times the largest term the gradient sums,
   * unfloored (zuqp#66): dual_tol no longer enters. A multiplier on the
   * wrong side by 1e-7 is refused at a scale of 1, whatever dual_tol. With
   * H = 1e4 the tolerance is 1e-5: 5e-6 is kept, and 2e-5 refused. With
   * H = 1e-16 it is 1e-25: 5e-26 is kept and 1e-24 refused, which a floor
   * of dual_tol kept. 1/2 h x^2 + f x with x <= 1 active at its upper side
   * has the multiplier -(h + f). */
  {
    const struct {
      double h, wrong, dual_tol;
      int kept;
    } cases[] = {
        {1, 1e-7, 1e-6, 0},  {1, 1e-7, 1e-12, 0},  {1e4, 5e-6, 1e-12, 1},
        {1e4, 2e-5, 1e-12, 0}, {1, 2e-6, 1e-6, 0}, {1e-16, 5e-26, 1e-12, 1},
        {1e-16, 1e-24, 1e-12, 0},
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
    /* A multiplier wrong by exactly the sign tolerance, 1e-9 times the
     * largest term (1, from H x), at an upper side (x <= 1, f = -1 + w,
     * multiplier -w) and at a lower one (x >= -1, f = 1 - w, multiplier
     * w); dual_tol, t here, no longer enters (zuqp#66). */
    for (side = 0; side < 2; side++) {
      const double w = 1e-9; /* ZQP_POLISH_SIGN_TOL, zqp_polish.c */
      f1[0] = side == 0 ? -1 + w : 1 - w;
      lo1[0] = side == 0 ? -5 : -1;
      up1[0] = side == 0 ? 1 : 5;
      problem_of(&p, 1, 1, H1, f1, NULL, lo1, up1, sense1);
      p.settings.dual_tol = t;
      outcome_alloc(&out, 1, 1);
      out.polished = 0;
      out.x[0] = side == 0 ? 1 : -1;
      out.lam[0] = side == 0 ? -w : w;
      out.active[0] = 1;
      out.lower[0] = side == 1;
      check(polish(&p, &out) == (perturb ? 0 : 1), g,
            side == 0 ? "a multiplier wrong by the sign tolerance, upper side"
                      : "a multiplier wrong by the sign tolerance, lower side");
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

/* --- binary ---------------------------------------------------------------- */

/* 1/2 x'Hx + f'x by hand, for the problem DAQP is given. */
static double daqp_objective(const double *H, const double *f, const double *x,
                             int n) {
  double v = 0;
  int i, j;
  for (i = 0; i < n; i++) {
    v += f[i] * x[i];
    for (j = 0; j < n; j++) v += 0.5 * x[i] * H[i * n + j] * x[j];
  }
  return v;
}

/* test-binary-check.R's mapping problem: n = 4, H zero but H[1][1] = 4,
 * f = (1, 2, 3, 4), binaries 0, 1 and 3 on (-1, 3), (0, 1) and (0, 1), x2
 * continuous on (-5, 5), and a binary row x0 + x1 on {0, 2}. */
typedef struct {
  double H[16], f[4], fu[4], reg[4], lo[5], up[5], A[4];
  int sense[5];
  zqp_problem p;
} mapping;

static void mapping_of(mapping *mp, int with_row) {
  const double lo[5] = {-1, 0, -5, 0, 0}, up[5] = {3, 1, 5, 1, 2},
               fu[4] = {1, 2, 3, 4}, A[4] = {1, 1, 0, 0};
  const int sense[5] = {DAQP_BINARY, DAQP_BINARY, 0, DAQP_BINARY, DAQP_BINARY};
  memset(mp, 0, sizeof(*mp));
  mp->H[1 * 4 + 1] = 4;
  memcpy(mp->lo, lo, sizeof(lo));
  memcpy(mp->up, up, sizeof(up));
  memcpy(mp->fu, fu, sizeof(fu));
  memcpy(mp->f, fu, sizeof(fu));
  memcpy(mp->A, A, sizeof(A));
  memcpy(mp->sense, sense, sizeof(sense));
  problem_of(&mp->p, 4, with_row ? 5 : 4, mp->H, mp->f, with_row ? mp->A : NULL,
             mp->lo, mp->up, mp->sense);
  mp->p.has_binary = 1;
  mp->p.reg = mp->reg;
  mp->p.f_user = mp->fu;
  mp->p.user_fval_bound = 10;
  mp->p.user_abs_subopt = 0.25;
  /* As zqp_pack.c does. */
  zqp_regularise_binaries(&mp->p);
  zqp_form_costs(&mp->p);
}

/* min 1/2 x0^2 - 0.3 x0 - x1 over x0 in {0, 1}, x1 in [-5, 5] and
 * x0 + x1 <= 4.5: H is singular, so DAQP takes the proximal path. The leaf
 * of x0 = 0 is (0, 4.5), value -4.5; that of x0 = 1 is (1, 3.5), -3.3. */
typedef struct {
  double H[4], f[2], A[2], lo[3], up[3];
  int sense[3];
  zqp_problem p;
} pair;

static void pair_of(pair *pp) {
  const double H[4] = {1, 0, 0, 0}, f[2] = {-0.3, -1}, A[2] = {1, 1},
               lo[3] = {0, -5, -DAQP_INF}, up[3] = {1, 5, 4.5};
  const int sense[3] = {DAQP_BINARY, 0, 0};
  memcpy(pp->H, H, sizeof(H));
  memcpy(pp->f, f, sizeof(f));
  memcpy(pp->A, A, sizeof(A));
  memcpy(pp->lo, lo, sizeof(lo));
  memcpy(pp->up, up, sizeof(up));
  memcpy(pp->sense, sense, sizeof(sense));
  problem_of(&pp->p, 2, 3, pp->H, pp->f, pp->A, pp->lo, pp->up, pp->sense);
  pp->p.has_binary = 1;
}

/* Every array of two models' problems, to the bit. */
static int same_problem(const zqp_problem *a, const zqp_problem *b) {
  const size_t n = (size_t)a->n, m = (size_t)a->m;
  return memcmp(a->H, b->H, n * n * sizeof(double)) == 0 &&
         memcmp(a->f, b->f, n * sizeof(double)) == 0 &&
         memcmp(a->A, b->A, (m - n) * n * sizeof(double)) == 0 &&
         memcmp(a->blower, b->blower, m * sizeof(double)) == 0 &&
         memcmp(a->bupper, b->bupper, m * sizeof(double)) == 0 &&
         memcmp(a->sense, b->sense, m * sizeof(int)) == 0;
}

static int same_outcome(const zqp_outcome *a, const zqp_outcome *b, int n,
                        int m) {
  return a->exitflag == b->exitflag && a->iterations == b->iterations &&
         a->nodes == b->nodes && a->n_prox == b->n_prox &&
         memcmp(a->x, b->x, (size_t)n * sizeof(double)) == 0 &&
         memcmp(a->lam, b->lam, (size_t)m * sizeof(double)) == 0;
}

static int test_binary(void) {
  const char *g = "binary";
  int start = failures, i;
  char msg[160];

  /* Exact regularisation: delta = 4, H's largest diagonal entry, for
   * binaries 0 and 3, whose rows and columns of H are zero; binary 1 has
   * curvature of its own. f moves by delta (l + u) / 2, the constant is
   * delta l u / 2 summed, -6, which DAQP is given as its fval_offset
   * (zuqp#58), and fval_bound is the caller's. */
  {
    mapping mp;
    const double x[4] = {3, 0.5, 1, 1}, off[4] = {1, 0.5, 1, 1};
    int diag_ok = 1;
    mapping_of(&mp, 0);
    check(mp.reg[0] == want(4) && mp.reg[1] == 0 && mp.reg[2] == 0 &&
              mp.reg[3] == 4,
          g, "reg: delta for the binaries with no curvature, 0 elsewhere");
    for (i = 0; i < 16; i++)
      if (mp.H[i] != (i == 0 || i == 5 || i == 15 ? 4 : 0)) diag_ok = 0;
    check(diag_ok, g, "H: delta on the regularised binaries' diagonal");
    check(mp.f[0] == want(1 - 4) && mp.f[1] == 2 && mp.f[2] == 3 &&
              mp.f[3] == 4 - 2 && mp.fu[0] == 1 && mp.fu[3] == 4,
          g, "f: the caller's less delta (l + u) / 2, f_user the caller's");
    check(mp.p.reg_const == want(-6) && zqp_fval_offset(&mp.p) == -6 &&
              mp.p.settings.fval_bound == HUGE_VAL &&
              mp.p.settings.abs_subopt == 0.25 && mp.p.f_exp == 0,
          g, "the constant as the offset, no fval_bound for DAQP, no exponent");
    /* At the binaries' sides DAQP's objective plus the constant is the
     * caller's, 11.5 at x by hand; off them, the term is delta/2 (x - l)
     * (x - u), -8 at x0 = 1. */
    check(zqp_objective(&mp.p, x) == want(11.5), g,
          "the caller's objective, regularisation left out");
    check(daqp_objective(mp.H, mp.f, x, 4) + mp.p.reg_const == want(11.5), g,
          "DAQP's objective plus the constant is the caller's at the sides");
    snprintf(msg, sizeof(msg), "off the sides, the term is -8: %g",
             daqp_objective(mp.H, mp.f, off, 4) + mp.p.reg_const -
                 zqp_objective(&mp.p, off));
    check(daqp_objective(mp.H, mp.f, off, 4) + mp.p.reg_const -
                  zqp_objective(&mp.p, off) ==
              want(-8),
          g, msg);
    /* No bound: DAQP is given none either way. */
    mp.p.user_fval_bound = DAQP_INF;
    zqp_form_costs(&mp.p);
    check(mp.p.settings.fval_bound == HUGE_VAL && mp.f[0] == -3, g,
          "no fval_bound for DAQP, f is formed again from f_user");
  }

  /* A coupled binary keeps its row; with no curvature in H at all delta is
   * 0 and nothing moves; without reg nothing is done. */
  {
    mapping mp;
    double H0[16];
    memset(&mp, 0, sizeof(mp));
    mapping_of(&mp, 0);
    /* Redone from the caller's H with H[0][2] = H[2][0] = 0.5. */
    memset(mp.H, 0, sizeof(mp.H));
    mp.H[5] = 4;
    mp.H[2] = mp.H[8] = 0.5;
    mp.H[10] = 1;
    zqp_regularise_binaries(&mp.p);
    zqp_form_costs(&mp.p);
    check(mp.reg[0] == 0 && mp.reg[3] == want(4) && mp.H[0] == 0 &&
              mp.H[15] == 4 && mp.f[0] == 1 && mp.p.reg_const == 0,
          g, "a binary coupled through H is not regularised");
    memset(mp.H, 0, sizeof(mp.H));
    zqp_regularise_binaries(&mp.p);
    zqp_form_costs(&mp.p);
    check(mp.reg[0] == 0 && mp.reg[3] == 0 && mp.H[0] == 0 && mp.H[15] == 0 &&
              mp.f[0] == 1 && mp.f[3] == 4 &&
              mp.p.settings.fval_bound == want(HUGE_VAL),
          g, "H zero: delta 0, nothing regularised");
    mp.H[5] = 4;
    memcpy(H0, mp.H, sizeof(H0));
    mp.p.reg = NULL;
    zqp_regularise_binaries(&mp.p);
    check(memcmp(H0, mp.H, sizeof(H0)) == 0 && perturb == 0, g,
          "without reg, H is untouched");
  }

  /* The leaf: each binary bound and row at its nearer side (the lower on a
   * tie), an equality; the caller's H and f; no binaries, no bound. */
  {
    mapping mp;
    const double x[4] = {2.9, 0.5, 1, 0.5};
    double qlo[5], qup[5], qH[16], H0[16], lo0[5], up0[5];
    int qsense[5], sense0[5], H_ok = 1;
    const double lo_want[5] = {3, 0, -5, 0, 2}, up_want[5] = {3, 0, 5, 0, 2};
    const int s_want[5] = {DAQP_ACTIVE + DAQP_IMMUTABLE,
                           DAQP_ACTIVE + DAQP_IMMUTABLE, 0,
                           DAQP_ACTIVE + DAQP_IMMUTABLE,
                           DAQP_ACTIVE + DAQP_IMMUTABLE};
    zqp_problem q;
    mapping_of(&mp, 1);
    memcpy(H0, mp.H, sizeof(H0));
    memcpy(lo0, mp.lo, sizeof(lo0));
    memcpy(up0, mp.up, sizeof(up0));
    memcpy(sense0, mp.sense, sizeof(sense0));
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = qH;
    zqp_fix_binaries(&mp.p, x, &q);
    check(max_abs_diff(qlo, lo_want, 5) == 0 &&
              max_abs_diff(qup, up_want, 5) == want(0),
          g, "the leaf's sides: x0 at 3, ties at the lower, the row at 2");
    check(memcmp(qsense, s_want, sizeof(s_want)) == 0, g,
          "the leaf's sense: fixed binaries an equality, the rest as given");
    for (i = 0; i < 16; i++)
      if (qH[i] != (i == 5 ? 4 : 0)) H_ok = 0;
    check(H_ok && q.H == qH && q.f == mp.fu && q.reg == NULL &&
              q.f_user == NULL && q.reg_const == 0,
          g, "the leaf is the caller's: H and f without regularisation");
    check(q.has_binary == 0 && q.settings.fval_bound == HUGE_VAL &&
              q.blower == qlo && q.A == mp.A && q.n == 4 && q.m == 5,
          g, "the leaf has no binaries and no bound on its objective");
    check(memcmp(H0, mp.H, sizeof(H0)) == 0 &&
              memcmp(lo0, mp.lo, sizeof(lo0)) == 0 &&
              memcmp(up0, mp.up, sizeof(up0)) == 0 &&
              memcmp(sense0, mp.sense, sizeof(sense0)) == 0,
          g, "the problem the leaf came from is untouched");
  }

  /* Without reg the leaf shares H and f. */
  {
    pair pp;
    const double x[2] = {0.6, 3};
    double qlo[3], qup[3];
    int qsense[3];
    zqp_problem q;
    pair_of(&pp);
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    zqp_fix_binaries(&pp.p, x, &q);
    check(q.H == pp.H && q.f == pp.f && qlo[0] == 1 && qup[0] == want(1) &&
              qsense[0] == DAQP_ACTIVE + DAQP_IMMUTABLE && qsense[1] == 0 &&
              qlo[2] == -DAQP_INF && qup[2] == 4.5,
          g, "without reg the leaf shares H and f; x0 = 0.6 fixed at 1");
  }

  /* The leaf's own eps_prox (zuqp#52): formed from the leaf, whose x0 is
   * fixed, so its kappa is max|f| / (1 * 5). Costs of 1, then x1's cost
   * -1e8 (kappa 2e7, and DAQP's automatic size made positive), then the
   * same with eps_prox 0, the caller's, which stands. */
  {
    pair pp;
    const double x[2] = {0.6, 3};
    const double user[3] = {DAQP_DEFAULT_EPS_PROX, DAQP_DEFAULT_EPS_PROX, 0};
    const double cost[3] = {-1, -1e8, -1e8};
    const double eps[3] = {DAQP_DEFAULT_EPS_PROX, -DAQP_DEFAULT_EPS_PROX, 0};
    double qlo[3], qup[3];
    int qsense[3], c;
    zqp_problem q;
    for (c = 0; c < 3; c++) {
      pair_of(&pp);
      pp.f[1] = cost[c];
      pp.p.user_eps_prox = user[c];
      q.blower = qlo;
      q.bupper = qup;
      q.sense = qsense;
      q.H = NULL;
      zqp_fix_binaries(&pp.p, x, &q);
      snprintf(msg, sizeof(msg), "the leaf's eps_prox at cost %g: %g, not %g",
               cost[c], q.settings.eps_prox, eps[c]);
      check(q.settings.eps_prox == want(eps[c]) &&
                q.user_eps_prox == user[c],
            g, msg);
    }
  }

  /* The gap, relative to the terms: at x_re = (0, 4.5) J = -4.5, the terms
   * 4.5; at (0, 4.5 - d) J = -4.5 + d. Straddled at ZQP_BNB_TOL. */
  {
    pair pp;
    const double re[2] = {0, 4.5};
    double bnb[2] = {0, 0}, gap;
    const double edge = ZQP_BNB_TOL * 4.5;
    pair_of(&pp);
    bnb[1] = 4.5 - edge * (1 + 1e-6);
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    snprintf(msg, sizeof(msg), "past ZQP_BNB_TOL by a part in 1e6: %.9g", gap);
    check(gap > want(ZQP_BNB_TOL) && fabs(gap / ZQP_BNB_TOL - 1 - 1e-6) < 1e-7,
          g, msg);
    bnb[1] = 4.5 - edge * (1 - 1e-6);
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    snprintf(msg, sizeof(msg), "below ZQP_BNB_TOL by a part in 1e6: %.9g", gap);
    check(!(gap > ZQP_BNB_TOL) && fabs(gap / ZQP_BNB_TOL - 1 + 1e-6) < 1e-7,
          g, msg);
    /* An incumbent below its leaf: negative, over its own larger terms. */
    bnb[1] = 4.5 + 0.5;
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    check(fabs(gap - want(-0.5 / 5)) < 1e-15, g,
          "an incumbent below its leaf: -d over its own terms");
    bnb[1] = HUGE_VAL;
    check(isnan(zqp_incumbent_gap(&pp.p, bnb, re)) != perturb, g,
          "not finite: NaN");
    /* zuqp#69: an optimum at the origin, where both points' terms are
     * rounding, against the floor sum |f_j| min(1, max(|l_j|, |u_j|)) over
     * the boxed variables: 0.3 * 1 + 1 * 1 = 1.3 (x1's bound of 5 counts
     * as 1); with x1 unbounded below, 0.3. */
    bnb[0] = bnb[1] = 0;
    {
      const double re0[2] = {0, 1e-14};
      gap = zqp_incumbent_gap(&pp.p, bnb, re0);
      snprintf(msg, sizeof(msg), "at the origin, over the box: %.17g", gap);
      check(fabs(gap / (1e-14 / 1.3) - 1) < want(1e-15), g, msg);
      pp.lo[1] = -DAQP_INF;
      gap = zqp_incumbent_gap(&pp.p, bnb, re0);
      check(fabs(gap / (1e-14 / 0.3) - 1) < 1e-15, g,
            "at the origin, a variable with an infinite bound counts nothing");
      pp.lo[1] = -5;
    }
    pp.f[0] = pp.f[1] = 0;
    check(zqp_incumbent_gap(&pp.p, bnb, bnb) == want(0), g,
          "every term 0: 0");
  }

  /* With reg the gap and the objective are the caller's: from (3, 0.5, 1, 1),
   * J = terms = 11.5, to (3, 0.5, 1, 0), 7.5: the gap is 4 / 11.5. */
  {
    mapping mp;
    const double bnb[4] = {3, 0.5, 1, 1}, re[4] = {3, 0.5, 1, 0};
    mapping_of(&mp, 0);
    check(fabs(zqp_incumbent_gap(&mp.p, bnb, re) - want(4 / 11.5)) < 1e-15, g,
          "with reg, the gap in the caller's terms");
  }

  /* D23's exponent undone: the caller's objective to the bit. */
  {
    double f[2] = {-3e-7, 1.5e-7}, x[2] = {1, 3};
    const double v = -3e-7 * 1 + 1.5e-7 * 3;
    zqp_problem p;
    problem_of(&p, 2, 2, NULL, f, NULL, NULL, NULL, NULL);
    zqp_form_costs(&p);
    check(p.f_exp == 22 && zqp_objective(&p, x) == want(v), g,
          "a scaled LP's objective is the caller's");
  }

  /* Through DAQP: branch and bound on the proximal path, then the leaf of
   * its incumbent, solved again, is (0, 4.5); the problem it came from is
   * untouched. */
  {
    pair pp;
    zqp_outcome out, leaf;
    double qlo[3], qup[3], H0[4], f0[2], A0[2], lo0[3], up0[3];
    const double x_want[2] = {0, 4.5};
    int qsense[3];
    zqp_problem q;
    pair_of(&pp);
    outcome_alloc(&out, 2, 3);
    outcome_alloc(&leaf, 2, 3);
    zqp_run_once(&pp.p, &out);
    check((out.exitflag == DAQP_EXIT_OPTIMAL ||
           out.exitflag == DAQP_EXIT_OPTIMAL_INEXACT) &&
              out.n_prox > 0 && fabs(out.x[0]) < 1e-6,
          g, "branch and bound on the proximal path: x0 = 0");
    memcpy(H0, pp.H, sizeof(H0));
    memcpy(f0, pp.f, sizeof(f0));
    memcpy(A0, pp.A, sizeof(A0));
    memcpy(lo0, pp.lo, sizeof(lo0));
    memcpy(up0, pp.up, sizeof(up0));
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    zqp_fix_binaries(&pp.p, out.x, &q);
    zqp_run_once(&q, &leaf);
    snprintf(msg, sizeof(msg), "the leaf, solved: flag %d, x (%.17g, %.17g)",
             leaf.exitflag, leaf.x[0], leaf.x[1]);
    check(leaf.exitflag == DAQP_EXIT_OPTIMAL &&
              max_abs_diff(leaf.x, x_want, 2) <= want(1e-9),
          g, msg);
    check(memcmp(H0, pp.H, sizeof(H0)) == 0 && memcmp(f0, pp.f, sizeof(f0)) == 0 &&
              memcmp(A0, pp.A, sizeof(A0)) == 0 &&
              memcmp(lo0, pp.lo, sizeof(lo0)) == 0 &&
              memcmp(up0, pp.up, sizeof(up0)) == 0,
          g, "the re-solve reads the problem and writes nothing of it");
    snprintf(msg, sizeof(msg), "the gap is finite: %g",
             zqp_incumbent_gap(&pp.p, out.x, leaf.x));
    check(isfinite(zqp_incumbent_gap(&pp.p, out.x, leaf.x)) != perturb, g, msg);
    outcome_free(&out);
    outcome_free(&leaf);
  }

  /* A model the re-solve ran on is its twin's to the bit: its problem, and
   * its next warm solve after the same update. */
  {
    pair pp;
    zqp_model *ma, *mb;
    pair_of(&pp);
    ma = zqp_model_alloc();
    mb = zqp_model_alloc();
    if (check(ma != NULL && mb != NULL && zqp_model_init(ma, &pp.p) &&
                  zqp_model_init(mb, &pp.p) && zqp_model_setup(ma, NULL) >= 0 &&
                  zqp_model_setup(mb, NULL) >= 0,
              g, "twin models")) {
      zqp_outcome oa, ob, leaf;
      double qlo[3], qup[3];
      int qsense[3];
      zqp_problem q;
      outcome_alloc(&oa, 2, 3);
      outcome_alloc(&ob, 2, 3);
      outcome_alloc(&leaf, 2, 3);
      zqp_model_solve(ma, &oa);
      zqp_model_solve(mb, &ob);
      check(same_outcome(&oa, &ob, 2, 3) && oa.n_prox > 0, g,
            "twins solve alike, on the proximal path");
      q.blower = qlo;
      q.bupper = qup;
      q.sense = qsense;
      q.H = NULL;
      zqp_fix_binaries(&ma->p, oa.x, &q);
      zqp_run_once(&q, &leaf);
      check(same_problem(&ma->p, &mb->p), g,
            "the re-solve leaves the model's problem as it was");
      ma->p.f[1] = want(-0.9);
      mb->p.f[1] = -0.9;
      zqp_form_costs(&ma->p);
      zqp_form_costs(&mb->p);
      check(zqp_model_update(ma, DAQP_UPDATE_v) >= 0 &&
                zqp_model_update(mb, DAQP_UPDATE_v) >= 0,
            g, "twins updated");
      outcome_free(&oa);
      outcome_free(&ob);
      outcome_alloc(&oa, 2, 3);
      outcome_alloc(&ob, 2, 3);
      zqp_model_solve(ma, &oa);
      zqp_model_solve(mb, &ob);
      check(same_outcome(&oa, &ob, 2, 3), g,
            "the next warm solve is the twin's, bit for bit");
      outcome_free(&oa);
      outcome_free(&ob);
      outcome_free(&leaf);
    }
    zqp_model_free(ma);
    zqp_model_free(mb);
  }

  /* A model with reg: its reg and f_user are its own copies, and f is
   * formed from them again. With a row, nine allocations: the model, H, f,
   * A, the sides, the sense, reg and f_user; each failed in turn. */
  {
    pair pp;
    double reg[2], fu[2];
    zqp_model *mdl;
    int fail_at;
    pair_of(&pp);
    pp.H[0] = 0;
    pp.H[3] = 1;
    memcpy(fu, pp.f, sizeof(fu));
    pp.p.reg = reg;
    pp.p.f_user = fu;
    zqp_regularise_binaries(&pp.p);
    zqp_form_costs(&pp.p);
    check(reg[0] == 1 && reg[1] == 0 && pp.H[0] == 1 && pp.f[0] == -0.3 - 0.5,
          g, "x0 with no curvature, regularised with delta 1");
    mdl = zqp_model_alloc();
    if (check(mdl != NULL && zqp_model_init(mdl, &pp.p), g, "a model with reg")) {
      check(mdl->p.reg != reg && mdl->p.f_user != fu &&
                mdl->p.reg[0] == 1 && mdl->p.reg[1] == 0 &&
                mdl->p.f_user[0] == -0.3 && mdl->p.f_user[1] == -1 &&
                mdl->p.reg_const == 0,
            g, "its reg and f_user are copies");
      mdl->p.f_user[0] = 2;
      zqp_form_costs(&mdl->p);
      check(mdl->p.f[0] == want(2 - 0.5) && pp.f[0] == -0.8, g,
            "its f is formed from its own f_user");
    }
    zqp_model_free(mdl);
    for (fail_at = 1; fail_at <= 10; fail_at++) {
      int made;
      zqp_model_fail_alloc(fail_at);
      mdl = zqp_model_alloc();
      made = mdl != NULL && zqp_model_init(mdl, &pp.p);
      if (fail_at <= 9) {
        snprintf(msg, sizeof(msg), "with reg, allocation %d fails", fail_at);
        check(made == (perturb ? 1 : 0), g, msg);
      } else {
        check(made && mdl->p.reg != NULL && mdl->p.f_user != NULL, g,
              "with reg, a tenth allocation fails nothing");
      }
      zqp_model_free(mdl);
    }
    zqp_model_fail_alloc(0);
  }

  printf("%s %s: exact regularisation by hand; the leaf, its gap at"
         " ZQP_BNB_TOL and its solve; a model the re-solve ran on as its"
         " twin\n",
         verdict(start), g);
  return failures - start;
}

/* --- flips ------------------------------------------------------------------ */

/* zuqp#40's one-flip check, by hand: three variables, x0 and x1 binary on
 * (0, up0) and (0, 1), x2 on [-5, 5], H = h I and f given, and a fourth
 * binary x3 whose sides are both 2, so that it has no other leaf. */
typedef struct {
  double H[16], f[4], lo[4], up[4];
  int sense[4];
  zqp_problem p;
} flips;

static void flips_of(flips *fp, double h, const double f[3], double up0) {
  const int sense[4] = {DAQP_BINARY, DAQP_BINARY, 0, DAQP_BINARY};
  const double lo[4] = {0, 0, -5, 2};
  int i;
  memset(fp, 0, sizeof(*fp));
  for (i = 0; i < 3; i++) fp->H[i * 4 + i] = h;
  fp->H[15] = h;
  memcpy(fp->f, f, 3 * sizeof(double));
  memcpy(fp->lo, lo, sizeof(lo));
  fp->up[0] = up0;
  fp->up[1] = 1;
  fp->up[2] = 5;
  fp->up[3] = 2;
  memcpy(fp->sense, sense, sizeof(sense));
  problem_of(&fp->p, 4, 4, h > 0 ? fp->H : NULL, fp->f, NULL, fp->lo, fp->up,
             fp->sense);
  fp->p.has_binary = 1;
  zqp_form_costs(&fp->p);
}

/* The leaf of fp at x, into q over the caller's arrays. */
static void leaf_of(flips *fp, const double *x, zqp_problem *q, double *lo,
                    double *up, int *sense) {
  q->blower = lo;
  q->bupper = up;
  q->sense = sense;
  q->H = NULL;
  q->f = NULL;
  zqp_fix_binaries(&fp->p, x, q);
}

static int test_flips(void) {
  const char *g = "flips";
  int start = failures;
  char msg[200];

  /* zqp_leaf_bound(): the leaf of (1, 0), multipliers (-1.3, 0.6, 0.25,
   * 7). Binary 0 steps from 1 to 0 and binary 1 from 0 to 1: dec is 1.3
   * and 0.6; x2 is not binary and x3 has no other side, so both are 0.
   * With f_exp = 2, each is a quarter, exactly. */
  {
    flips fp;
    const double f[3] = {0.3, 0.2, -1}, x[4] = {1, 0, 1, 2},
                 lam[4] = {-1.3, 0.6, 0.25, 7};
    double qlo[4], qup[4], dec[4], sum;
    int qsense[4];
    zqp_problem q;
    flips_of(&fp, 1, f, 1);
    leaf_of(&fp, x, &q, qlo, qup, qsense);
    sum = zqp_leaf_bound(&fp.p, &q, lam, dec);
    check(dec[0] == want(1.3) && dec[1] == 0.6 && dec[2] == 0 && dec[3] == 0 &&
              sum == 1.3 + 0.6,
          g, "the bound: lam_i step_i for each binary with two sides");
    fp.p.f_exp = 2;
    sum = zqp_leaf_bound(&fp.p, &q, lam, dec);
    check(dec[0] == want(0.325) && dec[1] == 0.15 && sum == 0.325 + 0.15, g,
          "the bound in the caller's units, past f_exp");
    fp.p.f_exp = 0;
    /* A multiplier of the other sign: no gain from that flip. */
    {
      const double lam2[4] = {1.3, -0.6, 0, 0};
      sum = zqp_leaf_bound(&fp.p, &q, lam2, dec);
      check(dec[0] == -1.3 && dec[1] == -0.6 && sum == want(0), g,
            "a negative dec_i adds nothing to the bound");
    }
  }

  /* zqp_leaf_tol(): at (0, 0, 1, 2) with H = I and f = (0.3, 0.2, -1, 0)
   * the objective's terms are 1 + (1 + 4) / 2 = 3.5 and its value is 1.5;
   * with abs_subopt 0.25 and rel_subopt 0.1, 3.5e-8 + 0.25 + 0.15. */
  {
    flips fp;
    const double f[3] = {0.3, 0.2, -1}, x[4] = {0, 0, 1, 2};
    flips_of(&fp, 1, f, 1);
    check(zqp_leaf_tol(&fp.p, x) == want(ZQP_BNB_TOL * 3.5), g,
          "the tolerance: ZQP_BNB_TOL of the terms");
    fp.p.user_abs_subopt = 0.25;
    fp.p.settings.rel_subopt = 0.1;
    snprintf(msg, sizeof(msg), "the tolerance with the caller's subopt: %.17g",
             zqp_leaf_tol(&fp.p, x));
    check(fabs(zqp_leaf_tol(&fp.p, x) - want(ZQP_BNB_TOL * 3.5 + 0.4)) <=
              1e-15,
          g, msg);
  }

  /* zqp_leaf_beats(): an LP with f = (1, 0, 0, 0), x = (1, 0, 0, 2) at 1,
   * its terms 1; y lower by d beats it past ZQP_BNB_TOL, 1e-8, and not
   * before; neither beats itself, and a NaN never beats. */
  {
    flips fp;
    const double f[3] = {1, 0, 0}, x[4] = {1, 0, 0, 2};
    double y[4] = {1, 0, 0, 2};
    flips_of(&fp, 0, f, 1);
    check(zqp_leaf_beats(&fp.p, x, y) == 0, g, "a leaf does not beat itself");
    y[0] = 1 - ZQP_BNB_TOL * (1 + want(1e-6));
    check(zqp_leaf_beats(&fp.p, x, y) == 1, g, "lower past ZQP_BNB_TOL: beats");
    y[0] = 1 - ZQP_BNB_TOL * (1 - want(1e-6));
    check(zqp_leaf_beats(&fp.p, x, y) == 0, g, "lower within it: does not");
    check(zqp_leaf_beats(&fp.p, y, x) == 0, g, "higher: does not");
    y[0] = NAN;
    check(zqp_leaf_beats(&fp.p, x, y) == 0 && zqp_leaf_beats(&fp.p, y, x) == 0,
          g, "a NaN never beats, nor is beaten");
  }

  /* zqp_flip_leaf(): H = 1e-9 I, f = (0.1, 0.1, -0.1), x0 on (0, 1e3).
   * The leaf of (0, 0) has bounds of 5 at most, so kappa is 0.1 / 5e-9 =
   * 2e7 and eps_prox is forced; x0 flipped to 1e3, kappa is 1e5 and it is
   * the caller's again; flipped back, forced. r keeps its arrays and its
   * sense's contents, and every other field is the leaf's. */
  {
    flips fp;
    const double f[3] = {0.1, 0.1, -0.1}, x[4] = {0, 0, 5, 2};
    double qlo[4], qup[4], rlo[4], rup[4];
    int qsense[4], rsense[4] = {42, 42, 42, 42};
    zqp_problem q, r, back;
    flips_of(&fp, 1e-9, f, 1e3);
    leaf_of(&fp, x, &q, qlo, qup, qsense);
    check(q.settings.eps_prox == want(1e-6), g, "the leaf of (0, 0): forced");
    r.blower = rlo;
    r.bupper = rup;
    r.sense = rsense;
    zqp_flip_leaf(&q, 0, 1e3, &r);
    check(r.blower == rlo && r.bupper == rup && r.sense == rsense &&
              rsense[0] == 42 && rsense[3] == 42 && r.H == q.H && r.f == q.f &&
              r.n == 4 && r.m == 4,
          g, "r keeps its arrays and its sense; the rest is the leaf's");
    check(rlo[0] == 1e3 && rup[0] == 1e3 && rlo[1] == 0 && rup[1] == 0 &&
              rlo[2] == -5 && rup[2] == 5 && rlo[3] == 2 && qlo[0] == 0,
          g, "x0 at its other side, the rest as the leaf's, the leaf as it was");
    check(r.settings.eps_prox == want(-1e-6), g,
          "flipped to 1e3: the caller's eps_prox");
    back.sense = rsense;
    {
      double blo[4], bup[4];
      back.blower = blo;
      back.bupper = bup;
      zqp_flip_leaf(&r, 0, 0, &back);
      check(back.settings.eps_prox == want(1e-6), g, "flipped back: forced");
    }
  }

  /* And its eta (zuqp#42): H = I, f = (1e-9, 1e-9, -1e-9), x0 on (0, 1e3).
   * The leaf of (0, 0) has bounds of 5 at most, under max|f|, so eta is
   * DAQP's automatic one times 1e-9; flipped to 1e3, the floor 1e-10 * 1 *
   * 1e3 is the larger. */
  {
    flips fp;
    const double f[3] = {1e-9, 1e-9, -1e-9}, x[4] = {0, 0, 5, 2};
    double qlo[4], qup[4], rlo[4], rup[4];
    int qsense[4], rsense[4];
    zqp_problem q, r;
    flips_of(&fp, 1, f, 1e3);
    leaf_of(&fp, x, &q, qlo, qup, qsense);
    r.blower = rlo;
    r.bupper = rup;
    r.sense = rsense;
    zqp_flip_leaf(&q, 0, 1e3, &r);
    check(q.settings.eta_prox == DAQP_AUTO_ETA_CAP * 1e-9 &&
              r.settings.eta_prox ==
                  want(DAQP_AUTO_ETA_CAP * (ZQP_ETA_FLOOR * 1 * 1e3)),
          g, "flipped to 1e3: eta from the leaf's own bounds");
  }

  /* zqp_run_leaves() against zqp_run_once() of each leaf: the QP above from
   * its leaf (0, 0), whose x2 is 5, x0 flipped to 1e3 (the caller's
   * eps_prox, n_prox 0) and then x1 to 1 (forced, so H is factored again,
   * n_prox > 0); and an LP, max 5 x0 + 4 x1 + 3 x2 over binaries and 2 x0
   * + 3 x1 + x2 <= 4 from its leaf (1, 0, 1), each binary flipped: (0, 0,
   * 1), (1, 1, 1), infeasible, and (1, 0, 0). */
  {
    flips fp;
    const double f[3] = {0.1, 0.1, -0.1}, x[4] = {0, 0, 5, 2};
    const double xw[2][4] = {{1e3, 0, 5, 2}, {0, 1, 5, 2}};
    const int flip[2] = {0, 1};
    const double side[2] = {1e3, 1};
    double qlo[4], qup[4], rlo[4], rup[4];
    int qsense[4], rsense[4], j;
    zqp_problem q, r, c;
    zqp_outcome o, outs[2], cold;
    flips_of(&fp, 1e-9, f, 1e3);
    leaf_of(&fp, x, &q, qlo, qup, qsense);
    outcome_alloc(&o, 4, 4);
    zqp_run_once(&q, &o);
    check(o.exitflag == DAQP_EXIT_OPTIMAL && fabs(o.x[2] - 5) <= 1e-9, g,
          "the QP's leaf (0, 0): x2 = 5");
    for (j = 0; j < 2; j++) outcome_alloc(&outs[j], 4, 4);
    r.blower = rlo;
    r.bupper = rup;
    r.sense = rsense;
    check(zqp_run_leaves(&q, &o, flip, side, 2, &r, outs) == 1, g,
          "the QP's two leaves solved");
    for (j = 0; j < 2; j++) {
      double clo[4], cup[4];
      int csense[4];
      c.blower = clo;
      c.bupper = cup;
      c.sense = csense;
      memcpy(csense, q.sense, sizeof(csense));
      zqp_flip_leaf(&q, flip[j], side[j], &c);
      outcome_alloc(&cold, 4, 4);
      zqp_run_once(&c, &cold);
      snprintf(msg, sizeof(msg),
               "QP leaf %d: flag %d, n_prox %d (cold %d), x0 %.17g, x2 %.17g",
               j, outs[j].exitflag, outs[j].n_prox, cold.n_prox, outs[j].x[0],
               outs[j].x[2]);
      check(outs[j].exitflag == DAQP_EXIT_OPTIMAL &&
                outs[j].n_prox == cold.n_prox &&
                (j == 0 ? cold.n_prox == 0 : cold.n_prox > 0) &&
                max_abs_diff(outs[j].x, xw[j], 4) <= want(1e-9 * 1e3) &&
                max_abs_diff(outs[j].x, cold.x, 4) <= 1e-9 * 1e3,
            g, msg);
      outcome_free(&cold);
    }
    /* k = 0: nothing solved, nothing written. */
    outs[0].exitflag = 99;
    check(zqp_run_leaves(&q, &o, flip, side, 0, &r, outs) == 1 &&
              outs[0].exitflag == 99,
          g, "no leaf: nothing solved");
    /* zuqp#38: the first setup's v lost, then nothing armed. */
    zqp_daqp_drop_v(1);
    check(zqp_run_leaves(&q, &o, flip, side, 2, &r, outs) ==
                  ZQP_EXIT_NO_MEMORY &&
              outs[0].setup_flag == ZQP_EXIT_NO_MEMORY &&
              outs[0].exitflag == ZQP_EXIT_NO_MEMORY,
          g, "the shared setup incomplete: ZQP_EXIT_NO_MEMORY");
    zqp_daqp_drop_v(0);
    outcome_free(&o);
    for (j = 0; j < 2; j++) outcome_free(&outs[j]);
  }
  {
    double fl[3] = {-5, -4, -3}, A[3] = {2, 3, 1},
           lo[4] = {0, 0, 0, -DAQP_INF}, up[4] = {1, 1, 1, 4}, qlo[4], qup[4],
           rlo[4], rup[4];
    int sense[4] = {DAQP_BINARY, DAQP_BINARY, DAQP_BINARY, 0}, qsense[4],
        rsense[4], j;
    const double x[3] = {1, 0, 1}, side[3] = {0, 1, 0};
    const double xw[3][3] = {{0, 0, 1}, {1, 1, 1}, {1, 0, 0}};
    const int flip[3] = {0, 1, 2},
              flag_want[3] = {DAQP_EXIT_OPTIMAL, DAQP_EXIT_INFEASIBLE,
                              DAQP_EXIT_OPTIMAL};
    zqp_problem p, q, r;
    zqp_outcome o, outs[3];
    problem_of(&p, 3, 4, NULL, fl, A, lo, up, sense);
    p.has_binary = 1;
    zqp_form_costs(&p);
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    q.f = NULL;
    zqp_fix_binaries(&p, x, &q);
    outcome_alloc(&o, 3, 4);
    zqp_run_once(&q, &o);
    for (j = 0; j < 3; j++) outcome_alloc(&outs[j], 3, 4);
    r.blower = rlo;
    r.bupper = rup;
    r.sense = rsense;
    check(zqp_run_leaves(&q, &o, flip, side, 3, &r, outs) == 1, g,
          "the LP's three leaves solved");
    for (j = 0; j < 3; j++) {
      snprintf(msg, sizeof(msg), "LP leaf %d: flag %d", j, outs[j].exitflag);
      check(outs[j].exitflag == flag_want[j] &&
                (flag_want[j] < 0 ||
                 max_abs_diff(outs[j].x, xw[j], 3) <= want(1e-9)),
            g, msg);
    }
    zqp_daqp_drop_v(2);
    check(zqp_run_leaves(&q, &o, flip, side, 3, &r, outs) ==
                  ZQP_EXIT_NO_MEMORY &&
              outs[1].setup_flag == ZQP_EXIT_NO_MEMORY &&
              outs[0].exitflag == want(DAQP_EXIT_OPTIMAL),
          g, "the LP's second setup incomplete: ZQP_EXIT_NO_MEMORY");
    zqp_daqp_drop_v(0);
    outcome_free(&o);
    for (j = 0; j < 3; j++) outcome_free(&outs[j]);
  }

  /* zuqp#71: sides {-1, 2}, where u - l (3) is not u + l (1). The leaf of
   * (-1, 2, 1, 2) fixes binary 0 at its lower side and binary 1 at its
   * upper; multipliers (0.5, -0.25): dec_0 = 0.5 * 3 and dec_1 = -0.25 *
   * -3, so the bound is 2.25; with f_exp = 2 a quarter of each; with the
   * other signs, no gain. */
  {
    flips fp;
    const double f[3] = {0.3, 0.2, -1}, x[4] = {-1, 2, 1, 2},
                 lam[4] = {0.5, -0.25, 0.25, 7},
                 lam2[4] = {-0.5, 0.25, 0, 0};
    double qlo[4], qup[4], dec[4], sum;
    int qsense[4];
    zqp_problem q;
    flips_of(&fp, 1, f, 1);
    fp.lo[0] = fp.lo[1] = -1;
    fp.up[0] = fp.up[1] = 2;
    leaf_of(&fp, x, &q, qlo, qup, qsense);
    check(qlo[0] == -1 && qup[0] == -1 && qlo[1] == 2 && qup[1] == 2, g,
          "sides {-1, 2}: the leaf of (-1, 2)");
    sum = zqp_leaf_bound(&fp.p, &q, lam, dec);
    snprintf(msg, sizeof(msg),
             "sides {-1, 2}: dec (%g, %g, %g, %g), bound %g; want (1.5, "
             "0.75, 0, 0), 2.25",
             dec[0], dec[1], dec[2], dec[3], sum);
    check(dec[0] == want(1.5) && dec[1] == 0.75 && dec[2] == 0 &&
              dec[3] == 0 && sum == 2.25,
          g, msg);
    fp.p.f_exp = 2;
    sum = zqp_leaf_bound(&fp.p, &q, lam, dec);
    check(dec[0] == 0.375 && dec[1] == 0.1875 && sum == want(0.5625), g,
          "sides {-1, 2}: the bound past f_exp = 2");
    fp.p.f_exp = 0;
    sum = zqp_leaf_bound(&fp.p, &q, lam2, dec);
    check(dec[0] == -1.5 && dec[1] == -0.75 && sum == want(0), g,
          "sides {-1, 2}: the other signs add nothing");
  }

  /* zuqp#72: leaves with unequal terms, where the smaller would move the
   * verdict. LP f = (1, 0, -1): x = (1, 0, 1, 2) at 0 with terms 2, y =
   * (0, 0, d, 2) at -d with terms d. y beats x when d is past 1e-8 of the
   * larger terms, x's 2, and not within it; then the larger terms y's. */
  {
    flips fp;
    const double f[3] = {1, 0, -1}, x[4] = {1, 0, 1, 2},
                 small[4] = {0, 0, 0, 2};
    double y[4] = {0, 0, 0, 2}, big[4] = {1, 0, 1, 2};
    flips_of(&fp, 0, f, 1);
    y[2] = ZQP_BNB_TOL * 2 * (1 + 1e-6);
    check(zqp_leaf_beats(&fp.p, x, y) == !perturb, g,
          "unequal terms: past 1e-8 of x's terms, y beats x");
    y[2] = ZQP_BNB_TOL * 2 * (1 - 1e-6);
    check(zqp_leaf_beats(&fp.p, x, y) == 0, g,
          "unequal terms: within 1e-8 of x's terms, it does not");
    /* x' = (0, 0, 0, 2) at 0, terms 0; y' = (1, 0, 1 + d, 2) at -d, terms
     * 2 + d. */
    big[2] = 1 + ZQP_BNB_TOL * 2 * (1 - 1e-6);
    check(zqp_leaf_beats(&fp.p, small, big) == 0, g,
          "unequal terms: within 1e-8 of y's terms, it does not");
    big[2] = 1 + ZQP_BNB_TOL * 2 * (1 + 1e-3);
    check(zqp_leaf_beats(&fp.p, small, big) == 1, g,
          "unequal terms: past 1e-8 of y's terms, y beats x");
  }

  /* zuqp#72: the leaf's tolerance and comparison in the caller's units at
   * f_exp > 0 (zuqp#47). H = [[2^-36, 2^-40], [2^-40, 2^-36]], f = -(2^-37,
   * 2^-37), box [-10, 10]^2: k = 36. At x = (1, -2) the caller's terms are
   * 3 2^-37 + (5 2^-36 + 4 2^-40) / 2 = 33 2^-39 (the quadratic's 2^-36
   * (1 + 4) + 2 2^-40 * 2 over 2), and y = (1 - 2^-16, -2) is below x by
   * about 70 of those tolerances, (1 - 2^-24, -2) by a quarter of one. */
  {
    double H[4], f[2], lo[2] = {-10, -10}, up[2] = {10, 10}, t;
    const double x[2] = {1, -2};
    double y[2];
    zqp_problem p;
    H[0] = H[3] = ldexp(1, -36);
    H[1] = H[2] = ldexp(1, -40);
    f[0] = f[1] = -ldexp(1, -37);
    problem_of(&p, 2, 2, H, f, NULL, lo, up, NULL);
    zqp_form_costs(&p);
    t = zqp_leaf_tol(&p, x);
    snprintf(msg, sizeof(msg), "f_exp %d: the leaf's tolerance %.17g, not "
             "%.17g", p.f_exp, t, ZQP_BNB_TOL * ldexp(33, -39));
    check(p.f_exp == 36 && t == want(ZQP_BNB_TOL * ldexp(33, -39)), g, msg);
    y[0] = 1 - ldexp(1, -16);
    y[1] = -2;
    check(zqp_leaf_beats(&p, x, y) == 1, g,
          "f_exp 36: (1 - 2^-16, -2) beats (1, -2)");
    y[0] = 1 - ldexp(1, -24);
    check(zqp_leaf_beats(&p, x, y) == 0, g,
          "f_exp 36: (1 - 2^-24, -2) is within the tolerance");
  }

  /* zuqp#73: the binary row second of two, sides {-1, 2}. Rows x0 - x1 on
   * [-5, 5] and x0 + x1 binary on {-1, 2}; at x = (0.5, 0.5) the binary
   * row is 1, nearer 2, while the first row, 0, would be nearer -1. */
  {
    double A[4] = {1, -1, 1, 1}, lo[4] = {-5, -5, -5, -1},
           up[4] = {5, 5, 5, 2}, qlo[4], qup[4], fx[2] = {1, 1};
    int sense[4] = {0, 0, 0, DAQP_BINARY}, qsense[4];
    const double x[2] = {0.5, 0.5};
    zqp_problem p, q;
    problem_of(&p, 2, 4, NULL, fx, A, lo, up, sense);
    p.has_binary = 1;
    zqp_form_costs(&p);
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    q.f = NULL;
    zqp_fix_binaries(&p, x, &q);
    snprintf(msg, sizeof(msg),
             "the second row, binary, fixed at [%g, %g], not 2; the first "
             "[%g, %g]",
             qlo[3], qup[3], qlo[2], qup[2]);
    check(qlo[3] == want(2) && qup[3] == 2 && qlo[2] == -5 && qup[2] == 5 &&
              qsense[3] == DAQP_ACTIVE + DAQP_IMMUTABLE && qsense[2] == 0,
          g, msg);
  }

  /* zuqp#73: exact regularisation at f_exp > 0. x0 binary on {0, 1} with no
   * curvature; x1, x2 with H = [[2^-36, 2^-40], [2^-40, 2^-36]]; f_user =
   * (2^-38, -2^-37, 2^-37); the box [-10, 10]. delta = 2^-36 and k = 36:
   * DAQP's f is (2^-38 - 2^-37, -2^-37, 2^-37) 2^36 = (-0.25, -0.5, 0.5),
   * and the leaf's own f is the caller's times 2^36, (0.25, -0.5, 0.5),
   * with delta taken off H's diagonal. */
  {
    double H[9] = {0}, f[3], fu[3], reg[3], lo[3] = {0, -10, -10},
           up[3] = {1, 10, 10}, qlo[3], qup[3], qH[9],
           qf[3] = {42, 42, 42};
    int sense[3] = {DAQP_BINARY, 0, 0}, qsense[3], i, h_ok = 1;
    const double x[3] = {0.75, 1, -1};
    zqp_problem p, q;
    H[4] = H[8] = ldexp(1, -36);
    H[5] = H[7] = ldexp(1, -40);
    fu[0] = ldexp(1, -38);
    fu[1] = -ldexp(1, -37);
    fu[2] = ldexp(1, -37);
    memcpy(f, fu, sizeof(f));
    problem_of(&p, 3, 3, H, f, NULL, lo, up, sense);
    p.has_binary = 1;
    p.reg = reg;
    p.f_user = fu;
    zqp_regularise_binaries(&p);
    zqp_form_costs(&p);
    snprintf(msg, sizeof(msg),
             "regularised at f_exp %d: delta %g, f (%g, %g, %g)", p.f_exp,
             reg[0], f[0], f[1], f[2]);
    check(reg[0] == ldexp(1, -36) && reg[1] == 0 && p.f_exp == 36 &&
              f[0] == -0.25 && f[1] == -0.5 && f[2] == 0.5 && H[0] == 1,
          g, msg);
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = qH;
    q.f = qf;
    zqp_fix_binaries(&p, x, &q);
    for (i = 0; i < 9; i++)
      if (qH[i] != (i == 4 || i == 8 ? 1 : (i == 5 || i == 7 ? 0.0625 : 0)))
        h_ok = 0;
    snprintf(msg, sizeof(msg),
             "the leaf at f_exp 36: f (%g, %g, %g), not (0.25, -0.5, 0.5); "
             "x0 at %g",
             qf[0], qf[1], qf[2], qlo[0]);
    check(q.f == qf && qf[0] == want(0.25) && qf[1] == -0.5 &&
              qf[2] == 0.5 && h_ok && q.H == qH && q.f_exp == 36 &&
              q.reg == NULL && qlo[0] == 1 && qup[0] == 1,
          g, msg);
  }

  /* zuqp#57: zqp_leaf_worse(), y worse than x by more than ZQP_KKT_TOL of
   * y's terms, straddled by a part in 1e6. LP f = (1, 0, -1): x = (0, 0,
   * 0, 2) at 0; y = (1, 0, 1 - e, 2) at e, with terms 2 - e, is worse when
   * e > 1e-4 (2 - e), past e = 2e-4 / (1 + 1e-4). With abs_subopt 0.5 a
   * far worse y is within the suboptimality, so not worse. */
  {
    flips fp;
    const double f[3] = {1, 0, -1}, x[4] = {0, 0, 0, 2};
    double y[4] = {1, 0, 1, 2}, e;
    flips_of(&fp, 0, f, 1);
    e = ZQP_KKT_TOL * 2 / (1 + ZQP_KKT_TOL) * (1 + 1e-6);
    y[2] = 1 - e;
    check(zqp_leaf_worse(&fp.p, x, y) == !perturb, g,
          "worse past 1e-4 of the leaf's terms by a part in 1e6");
    e = ZQP_KKT_TOL * 2 / (1 + ZQP_KKT_TOL) * (1 - 1e-6);
    y[2] = 1 - e;
    check(zqp_leaf_worse(&fp.p, x, y) == 0, g,
          "worse within 1e-4 of the leaf's terms by a part in 1e6: not");
    y[2] = 0.5;
    check(zqp_leaf_worse(&fp.p, x, y) == 1 && zqp_leaf_worse(&fp.p, y, x) == 0,
          g, "far worse, and the other way better");
    fp.p.user_abs_subopt = 0.5;
    check(zqp_leaf_worse(&fp.p, x, y) == 0, g,
          "within abs_subopt: not worse");
    y[2] = HUGE_VAL;
    check(zqp_leaf_worse(&fp.p, x, y) == 0, g, "not finite: not worse");
  }

  printf("%s %s: the leaf's bound, tolerance and comparison by hand; a flip's"
         " leaf and its eps_prox; the leaves solved, warm as cold\n",
         verdict(start), g);
  return failures - start;
}

/* --- alloc ------------------------------------------------------------------ */

/* zqp_daqp_allocated() (zuqp#38) on workspaces DAQP set up: complete, then
 * with each array it checks set to NULL in turn, and the arrays it must
 * not ask for (M and Mu without general rows) absent; and the test hook
 * zqp_daqp_drop_v() through zqp_run_once() and a model, k counted across
 * setups. ctest/alloc-test.c fails DAQP's real allocations. */

/* One pointer field of a workspace, by address. */
#define ZQP_FIELD(w, f) ((void **)&(w).f)

static int null_each(const char *g, DAQPWorkspace *w, const DAQPProblem *qp,
                     void **fields[], const char *names[], int k) {
  int i, missed = 0;
  char msg[160];
  for (i = 0; i < k; i++) {
    void *keep = *fields[i];
    *fields[i] = NULL;
    snprintf(msg, sizeof(msg), "a null %s is refused", names[i]);
    if (!check(zqp_daqp_allocated(w, qp) == 0, g, msg)) missed++;
    *fields[i] = keep;
  }
  return missed;
}

static int test_alloc(void) {
  const char *g = "alloc";
  int start = failures;
  /* A QP with a row and a binary: min 1/2 x'Hx - x1 - x2, x1 + x2 <= 1.5,
   * x1 in {0, 1}, 0 <= x2 <= 2. */
  double H[4] = {2, 0.5, 0.5, 1}, f[2] = {-1, -1}, A[2] = {1, 1};
  double up[3] = {1, 2, 1.5}, lo[3] = {0, 0, -DAQP_INF};
  int sense[3] = {DAQP_BINARY, 0, 0};
  DAQPProblem qp;
  DAQPWorkspace w;
  DAQPSettings settings;
  daqp_default_settings(&settings);
  memset(&qp, 0, sizeof(qp));
  qp.n = 2;
  qp.m = 3;
  qp.ms = 2;
  qp.H = H;
  qp.f = f;
  qp.A = A;
  qp.bupper = up;
  qp.blower = lo;
  qp.sense = sense;
  memset(&w, 0, sizeof(w));
  w.settings = &settings;
  if (check(setup_daqp_main(&qp, &w, NULL, 0) >= 0, g, "the setup")) {
    void **fields[] = {
        ZQP_FIELD(w, lam),        ZQP_FIELD(w, lam_star),
        ZQP_FIELD(w, WS),         ZQP_FIELD(w, D),
        ZQP_FIELD(w, xldl),       ZQP_FIELD(w, zldl),
        ZQP_FIELD(w, L),          ZQP_FIELD(w, u),
        ZQP_FIELD(w, xold),       ZQP_FIELD(w, prox_mask),
        ZQP_FIELD(w, scaling),    ZQP_FIELD(w, dupper),
        ZQP_FIELD(w, dlower),     ZQP_FIELD(w, sense),
        ZQP_FIELD(w, M),          ZQP_FIELD(w, Mu),
        ZQP_FIELD(w, v),          ZQP_FIELD(w, bnb->bin_ids),
        ZQP_FIELD(w, bnb->tree),  ZQP_FIELD(w, bnb->tree_WS),
        ZQP_FIELD(w, bnb->fixed_ids), ZQP_FIELD(w, bnb->root_WS),
        ZQP_FIELD(w, bnb->RinvD), ZQP_FIELD(w, bnb->reg),
        ZQP_FIELD(w, bnb->xtmp),  ZQP_FIELD(w, bnb->mark)};
    const char *names[] = {
        "lam",           "lam_star",       "WS",           "D",
        "xldl",          "zldl",           "L",            "u",
        "xold",          "prox_mask",      "scaling",      "dupper",
        "dlower",        "sense",          "M",            "Mu",
        "v",             "bnb->bin_ids",   "bnb->tree",    "bnb->tree_WS",
        "bnb->fixed_ids", "bnb->root_WS",  "bnb->RinvD",   "bnb->reg",
        "bnb->xtmp",     "bnb->mark"};
    const int k = (int)(sizeof(names) / sizeof(names[0]));
    check(zqp_daqp_allocated(&w, &qp) == (perturb ? 0 : 1), g,
          "a complete workspace passes");
    null_each(g, &w, &qp, fields, names, k);
    /* H's factor: Rinv, or RinvD for a diagonal H; neither is refused. */
    {
      void *keep = w.Rinv, *keep_d = w.RinvD;
      w.Rinv = NULL;
      w.RinvD = NULL;
      check(zqp_daqp_allocated(&w, &qp) == 0, g,
            "neither Rinv nor RinvD is refused");
      w.RinvD = keep != NULL ? keep : keep_d;
      check(zqp_daqp_allocated(&w, &qp) == 1, g, "RinvD alone passes");
      w.Rinv = keep;
      w.RinvD = keep_d;
    }
    w.settings = NULL;
    free_daqp_workspace(&w);
    free_daqp_ldp(&w);
  }
  /* Without general rows M is n x 0 and Mu NULL: neither is asked for. */
  {
    double ub[2] = {1, 2}, lb[2] = {0, 0};
    DAQPProblem q2 = qp;
    q2.m = 2;
    q2.A = NULL;
    q2.bupper = ub;
    q2.blower = lb;
    q2.sense = NULL;
    memset(&w, 0, sizeof(w));
    w.settings = &settings;
    if (check(setup_daqp_main(&q2, &w, NULL, 0) >= 0, g, "a box's setup")) {
      void *keep = w.M;
      w.M = NULL;
      check(w.Mu == NULL && zqp_daqp_allocated(&w, &q2) == 1, g,
            "without rows M and Mu are not asked for");
      w.M = keep;
      w.settings = NULL;
      free_daqp_workspace(&w);
      free_daqp_ldp(&w);
    }
  }
  /* The hook, through zqp_run_once(): the k-th setup from now loses v, and
   * only that one. min 1/2 |x|^2 - x1 - x2, x1 + x2 <= 1: (1/2, 1/2). */
  {
    double H2[4] = {1, 0, 0, 1}, f2[2] = {-1, -1}, A2[2] = {1, 1};
    double lo2[3] = {0, 0, -DAQP_INF}, up2[3] = {2, 2, 1};
    const double x_want[2] = {0.5, 0.5};
    zqp_problem p;
    zqp_outcome out;
    int flags[3], i, right = 1;
    problem_of(&p, 2, 3, H2, f2, A2, lo2, up2, NULL);
    outcome_alloc(&out, 2, 3);
    zqp_daqp_drop_v(2);
    for (i = 0; i < 3; i++) {
      zqp_run_once(&p, &out);
      flags[i] = out.setup_flag;
      if (i != 1 && !(out.exitflag == DAQP_EXIT_OPTIMAL &&
                      max_abs_diff(out.x, x_want, 2) <= want(1e-12)))
        right = 0;
    }
    check(flags[0] == 1 && flags[1] == ZQP_EXIT_NO_MEMORY && flags[2] == 1 &&
              out.exitflag == DAQP_EXIT_OPTIMAL && right,
          g, "the hook's second setup is refused, the others solve");
    zqp_run_once(&p, &out);
    zqp_daqp_drop_v(1);
    zqp_run_once(&p, &out);
    check(out.setup_flag == ZQP_EXIT_NO_MEMORY &&
              out.exitflag == ZQP_EXIT_NO_MEMORY && out.iterations == 0 &&
              out.nodes == 0 && out.n_prox == 0 && out.reduced == 0,
          g, "a refused setup's outcome");
    /* A model: its setup refused leaves it not ready, and the next setup
     * makes it. */
    {
      zqp_model *mdl = zqp_model_alloc();
      zqp_outcome mo;
      outcome_alloc(&mo, 2, 3);
      if (check(mdl != NULL && zqp_model_init(mdl, &p), g, "a model")) {
        zqp_daqp_drop_v(1);
        check(zqp_model_setup(mdl, NULL) == ZQP_EXIT_NO_MEMORY &&
                  mdl->ready == 0 && mdl->work.lam == NULL,
              g, "a model's refused setup: not ready, its workspace zeroed");
        zqp_daqp_drop_v(1);
        zqp_model_solve(mdl, &mo);
        check(mo.setup_flag == ZQP_EXIT_NO_MEMORY && mdl->ready == 0 &&
                  mdl->solves == 0,
              g, "a solve that sets the model up again, refused: no solve");
        zqp_model_solve(mdl, &mo);
        check(mdl->ready == 1 && mo.exitflag == DAQP_EXIT_OPTIMAL &&
                  max_abs_diff(mo.x, x_want, 2) <= 1e-12 && mdl->solves == 1,
              g, "the next solve sets it up and solves");
      }
      zqp_model_free(mdl);
      outcome_free(&mo);
    }
    outcome_free(&out);
  }
  printf("%s %s: zqp_daqp_allocated() refuses each missing array; the"
         " drop hook through a solve and a model\n",
         verdict(start), g);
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
  groups++, groups_failed += test_binary() > 0;
  groups++, groups_failed += test_flips() > 0;
  groups++, groups_failed += test_alloc() > 0;
  if (perturb) {
    printf("%s canary: %d of %d groups saw their oracle move\n",
           groups_failed == groups ? "ok  " : "FAIL", groups_failed, groups);
    return groups_failed == groups ? 0 : 1;
  }
  printf("%s %d of %d groups passed\n", groups_failed == 0 ? "ok  " : "FAIL",
         groups - groups_failed, groups);
  return groups_failed == 0 ? 0 : 1;
}
