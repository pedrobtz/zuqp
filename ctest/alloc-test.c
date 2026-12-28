/* zqp-alloc-test (zuqp#38): DAQP checks none of its allocations, and a null
 * work->v made it solve with f taken as 0 and report the wrong point as
 * optimal. zuqp checks DAQP's workspace after setup (zqp_daqp_allocated())
 * and refuses with ZQP_EXIT_NO_MEMORY when an array is missing.
 *
 * DAQP is built here with -include hook.h (ctest/Makefile, never the
 * package build), so that its every malloc() and calloc() is counted, and
 * zuqp's plain C, built as for zqp-test, solves nine problems whose
 * solution is worked out by hand: one-shot QPs (positive definite, with an
 * equality that DAQP eliminates, semidefinite), an LP, MIQPs (positive
 * definite and semidefinite), an MILP, a model through two updates, and
 * the two leaves one flip from an MIQP's leaf in one workspace (zuqp#40).
 * Each of DAQP's allocations is failed in turn, in a forked child, so that a
 * crash does not end the sweep. Each run ends as one of:
 *
 *   refused    zuqp's ZQP_EXIT_NO_MEMORY
 *   no success a status that claims no solution
 *   right      a success at the solution
 *   crash      SIGSEGV or SIGBUS: DAQP's setup wrote through the null
 *              pointer before it returned, out of zuqp's reach (design
 *              section 11)
 *   wrong      a success at another point: the failure this checks
 *
 * The group fails on any wrong run, on a child that ends otherwise (an abort
 * is a heap error, not a null dereference), and when a run with nothing
 * failed is not right. Windows has no fork(), so there only the runs with
 * nothing failed are made. Not run under the sanitizers, which report
 * DAQP's null dereferences themselves.
 *
 *   zqp-alloc-test             exit 0 when the group passes
 *   zqp-alloc-test --perturb   move every solution; exit 0 only when the
 *                              group then fails (the canary)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "hook-api.h"
#include "zqp.h"

#ifndef _WIN32
#include <signal.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>
#endif

static int perturb = 0;

/* The verdicts, as a child's exit status. */
enum { REFUSED = 10, NO_SUCCESS, RIGHT, WRONG };

/* One problem: its arrays, and its solution worked out by hand. */
typedef struct {
  const char *name;
  int n, m, binaries;
  double H[9], f[3], A[9], lo[6], up[6];
  int sense[6];
  double x[3];
} problem;

#define INF DAQP_INF
#define BIN DAQP_BINARY
#define EQ (DAQP_ACTIVE + DAQP_IMMUTABLE)

static const problem problems[] = {
    /* min 1/2 |x|^2 - x1 - x2, x1 + x2 <= 1, 0 <= x <= 2: (1/2, 1/2). */
    {"qp_pd", 2, 3, 0, {1, 0, 0, 1}, {-1, -1}, {1, 1},
     {0, 0, -INF}, {2, 2, 1}, {0}, {0.5, 0.5}},
    /* min 1/2 |x|^2 - x1 - 2 x2 - 3 x3, x1 + x2 + x3 = 1, x1 - x2 <= 1/2,
     * 0 <= x <= 2: x = max(0, c - 2) sums to 1, so (0, 0, 1). DAQP
     * eliminates the equality (DAQP_UPDATE_eliminate). */
    {"qp_eq", 3, 5, 0, {1, 0, 0, 0, 1, 0, 0, 0, 1}, {-1, -2, -3},
     {1, 1, 1, 1, -1, 0},
     {0, 0, 0, 1, -INF}, {2, 2, 2, 1, 0.5}, {0, 0, 0, EQ, 0}, {0, 0, 1}},
    /* H = diag(1, 0): on x1 + x2 = 1 the objective is x1^2 / 2 - 1, so
     * (0, 1). The proximal path. */
    {"qp_semidef", 2, 3, 0, {1, 0, 0, 0}, {-1, -1}, {1, 1},
     {0, 0, -INF}, {2, 2, 1}, {0}, {0, 1}},
    /* min -x1 - 2 x2, x1 + x2 <= 1, 0 <= x <= 2: (0, 1). */
    {"lp", 2, 3, 0, {0}, {-1, -2}, {1, 1},
     {0, 0, -INF}, {2, 2, 1}, {0}, {0, 1}},
    /* x1, x2 binary in {0, 1}, x3 in [-1, 3], x1 + x2 + x3 <= 2.5. The
     * leaves: (0, 0) is x3^2 / 2 - 2 x3, at x3 = 2, -2; (1, 0) is 0 plus
     * that with x3 <= 1.5, -1.875; (0, 1) is 2.5 + x3^2 / 2 - 1.7 x3 with
     * x3 <= 1.5, 1.075; (1, 1) is 3 + x3^2 / 2 - 1.7 x3 with x3 <= 0.5,
     * 2.275. So (0, 0, 2). */
    {"miqp_pd", 3, 4, 2, {2, 0.5, 0, 0.5, 2, 0.3, 0, 0.3, 1}, {-1, 1.5, -2},
     {1, 1, 1},
     {0, 0, -1, -INF}, {1, 1, 3, 2.5}, {BIN, BIN, 0, 0}, {0, 0, 2}},
    /* Klee and Minty's cube with x1 binary and H = diag(0, 1, 0) (zuqp#35):
     * the leaf of x1 = 0 is (0, 0, 125), value -125, and of x1 = 1 (1, 0,
     * 117), -121 (helper-binary.R's km_leaf()). */
    {"miqp_semidef", 3, 6, 1, {0, 0, 0, 0, 1, 0, 0, 0, 0}, {-4, -2, -1},
     {1, 0, 0, 4, 1, 0, 8, 4, 1},
     {0, 0, 0, -INF, -INF, -INF}, {1, INF, INF, 5, 25, 125},
     {BIN, 0, 0, 0, 0, 0}, {0, 0, 125}},
    /* A knapsack: max 5 x1 + 4 x2 + 3 x3, 2 x1 + 3 x2 + x3 <= 4, x binary:
     * (1, 1, *) weighs 5 or more, (1, 0, 1) weighs 3 and is worth 8, the
     * most. */
    {"milp", 3, 4, 3, {0}, {-5, -4, -3}, {2, 3, 1},
     {0, 0, 0, -INF}, {1, 1, 1, 4}, {BIN, BIN, BIN, 0}, {1, 0, 1}},
};
#define N_PROBLEMS (int)(sizeof(problems) / sizeof(problems[0]))

/* problems[k] as zqp_pack.c would leave it, in the caller's buffers. */
static void problem_of(const problem *t, zqp_problem *p, double *H, double *f,
                       double *A, double *lo, double *up, int *sense) {
  const int n = t->n, r = t->m - t->n;
  memcpy(f, t->f, (size_t)n * sizeof(double));
  memcpy(A, t->A, (size_t)(r * n) * sizeof(double));
  memcpy(lo, t->lo, (size_t)t->m * sizeof(double));
  memcpy(up, t->up, (size_t)t->m * sizeof(double));
  memcpy(sense, t->sense, (size_t)t->m * sizeof(int));
  memcpy(H, t->H, (size_t)(n * n) * sizeof(double));
  memset(p, 0, sizeof(*p));
  p->n = n;
  p->m = t->m;
  p->ms = n;
  p->H = strcmp(t->name, "lp") == 0 || strcmp(t->name, "milp") == 0 ? NULL
                                                                      : H;
  p->f = f;
  p->A = r > 0 ? A : NULL;
  p->blower = lo;
  p->bupper = up;
  p->sense = sense;
  p->has_binary = t->binaries > 0;
  daqp_default_settings(&p->settings);
  p->user_fval_bound = p->settings.fval_bound;
  p->user_abs_subopt = p->settings.abs_subopt;
  p->user_eta_prox = p->settings.eta_prox;
  p->user_eps_prox = p->settings.eps_prox;
}

/* A success (D18, without zuqp's R-side checks) at `want`, to 1e-6. */
static int verdict(int setup_flag, int code, int binary, const double *x,
                   const double *want, int n) {
  int i;
  if (setup_flag == ZQP_EXIT_NO_MEMORY) return REFUSED;
  if (!(code == DAQP_EXIT_OPTIMAL || code == DAQP_EXIT_SOFT_OPTIMAL ||
        (code == DAQP_EXIT_OPTIMAL_INEXACT && binary)))
    return NO_SUCCESS;
  for (i = 0; i < n; i++) {
    const double w = want[i] + (perturb ? 1e-3 * (1 + fabs(want[i])) : 0);
    if (!(fabs(x[i] - w) <= 1e-6 * (1 + fabs(w)))) return WRONG;
  }
  return RIGHT;
}

/* One-shot: zqp_run_once(). */
static int run_problem(const problem *t) {
  double H[9], f[3], A[9], lo[6], up[6], x[3], lam[6];
  int sense[6], active[6], lower[6];
  zqp_problem p;
  zqp_outcome out;
  problem_of(t, &p, H, f, A, lo, up, sense);
  memset(&out, 0, sizeof(out));
  out.x = x;
  out.lam = lam;
  out.active = active;
  out.lower = lower;
  zqp_run_once(&p, &out);
  return verdict(out.setup_flag, out.exitflag, t->binaries > 0, x, t->x,
                 t->n);
}

/* A model of qp_pd: solved, then f = (-1, 0), whose solution is (1, 0),
 * then x1 + x2 <= 1/2 as well, whose solution is (1/2, 0). The first
 * verdict that is not right is the model's. */
static int run_model(void) {
  const double want[3][2] = {{0.5, 0.5}, {1, 0}, {0.5, 0}};
  double H[9], f[3], A[9], lo[6], up[6], x[2], lam[3];
  int sense[6], active[3], lower[3], step, flag, v;
  zqp_problem p;
  zqp_outcome out;
  zqp_model *mdl = zqp_model_alloc();
  if (mdl == NULL) return NO_SUCCESS;
  problem_of(&problems[0], &p, H, f, A, lo, up, sense);
  if (!zqp_model_init(mdl, &p)) return NO_SUCCESS;
  flag = zqp_model_setup(mdl, NULL);
  if (flag == ZQP_EXIT_NO_MEMORY) return REFUSED;
  for (step = 0; step < 3; step++) {
    if (step == 1) {
      mdl->p.f[0] = -1;
      mdl->p.f[1] = 0;
      flag = zqp_model_update(mdl, DAQP_UPDATE_v);
    } else if (step == 2) {
      mdl->p.bupper[2] = 0.5;
      flag = zqp_model_update(mdl, DAQP_UPDATE_d);
    }
    if (flag == ZQP_EXIT_NO_MEMORY) return REFUSED;
    memset(&out, 0, sizeof(out));
    out.x = x;
    out.lam = lam;
    out.active = active;
    out.lower = lower;
    zqp_model_solve(mdl, &out);
    v = verdict(out.setup_flag, out.exitflag, 0, x, want[step], 2);
    if (v != RIGHT) return v;
  }
  zqp_model_free(mdl);
  return RIGHT;
}

/* zuqp#40: miqp_pd's leaf of (0, 0), solved, and the two leaves one flip
 * away solved by zqp_run_leaves() in one workspace: (1, 0) is x3^2 / 2 -
 * 2 x3 with x3 <= 1.5, so (1, 0, 1.5); (0, 1) is 2.5 + x3^2 / 2 - 1.7 x3
 * with x3 <= 1.5, so (0, 1, 1.5). The first verdict that is not right is
 * the case's. */
static int run_leaves(void) {
  const double inc[3] = {0, 0, 2}, side[2] = {1, 1};
  const double want[2][3] = {{1, 0, 1.5}, {0, 1, 1.5}};
  const int flip[2] = {0, 1};
  double H[9], f[3], A[9], lo[6], up[6], qlo[6], qup[6], rlo[6], rup[6],
      x[3][3], lam[3][4];
  int sense[6], qsense[6], rsense[6], active[3][4], lower[3][4], j, v;
  zqp_problem p, q, r;
  zqp_outcome o, outs[2];
  problem_of(&problems[4], &p, H, f, A, lo, up, sense);
  q.blower = qlo;
  q.bupper = qup;
  q.sense = qsense;
  q.H = NULL;
  q.f = NULL;
  zqp_fix_binaries(&p, inc, &q);
  memset(&o, 0, sizeof(o));
  o.x = x[2];
  o.lam = lam[2];
  o.active = active[2];
  o.lower = lower[2];
  zqp_run_once(&q, &o);
  v = verdict(o.setup_flag, o.exitflag, 0, o.x, inc, 3);
  if (v != RIGHT) return v;
  for (j = 0; j < 2; j++) {
    memset(&outs[j], 0, sizeof(outs[j]));
    outs[j].x = x[j];
    outs[j].lam = lam[j];
    outs[j].active = active[j];
    outs[j].lower = lower[j];
  }
  r.blower = rlo;
  r.bupper = rup;
  r.sense = rsense;
  if (zqp_run_leaves(&q, &o, flip, side, 2, &r, outs) == ZQP_EXIT_NO_MEMORY)
    return REFUSED;
  for (j = 0; j < 2; j++) {
    v = verdict(outs[j].setup_flag, outs[j].exitflag, 0, x[j], want[j], 3);
    if (v != RIGHT) return v;
  }
  return RIGHT;
}

static int run_case(int c) {
  if (c < N_PROBLEMS) return run_problem(&problems[c]);
  return c == N_PROBLEMS ? run_model() : run_leaves();
}

static const char *case_name(int c) {
  if (c < N_PROBLEMS) return problems[c].name;
  return c == N_PROBLEMS ? "model" : "leaves";
}

#ifndef _WIN32
/* run_case(c) with DAQP's k-th allocation failed, in a child. */
static int child(int c, long k) {
  pid_t pid;
  int status;
  fflush(stdout);
  pid = fork();
  if (pid < 0) return -1;
  if (pid == 0) {
    zqp_hook_arm(k);
    _exit(run_case(c)); /* no atexit handlers: the child only reports */
  }
  if (waitpid(pid, &status, 0) != pid) return -1;
  if (WIFSIGNALED(status) && WTERMSIG(status) == SIGSEGV) return 0; /* crash */
#ifdef SIGBUS
  if (WIFSIGNALED(status) && WTERMSIG(status) == SIGBUS) return 0;
#endif
  if (WIFEXITED(status) && WEXITSTATUS(status) >= REFUSED &&
      WEXITSTATUS(status) <= WRONG)
    return WEXITSTATUS(status);
  return -1;
}
#endif

int main(int argc, char **argv) {
  int c, i, failed = 0;
  long positions = 0, tally[WRONG + 1] = {0};
  const int cases = N_PROBLEMS + 2;
  for (i = 1; i < argc; i++) {
    if (strcmp(argv[i], "--perturb") == 0) {
      perturb = 1;
    } else {
      fprintf(stderr, "usage: zqp-alloc-test [--perturb]\n");
      return 2;
    }
  }
  if (perturb) printf("(--perturb: every solution moved; the group must fail)\n");
  for (c = 0; c < cases; c++) {
    long count;
    int v;
    zqp_hook_arm(0);
    v = run_case(c);
    count = zqp_hook_count();
    if (v != RIGHT) {
      if (!perturb)
        printf("FAIL alloc: %s with no allocation failed: verdict %d\n",
               case_name(c), v);
      failed++;
    }
#ifdef _WIN32
    (void)count;
#else
    {
      long k;
      for (k = 1; k <= count; k++) {
        v = child(c, k);
        positions++;
        if (v < 0 || v == WRONG) {
          if (!perturb)
            printf("FAIL alloc: %s, allocation %ld of %ld: %s\n",
                   case_name(c), k, count,
                   v == WRONG ? "a wrong success" : "ended otherwise");
          failed++;
        }
        if (v >= 0) tally[v]++;
      }
    }
#endif
  }
#ifdef _WIN32
  printf("     alloc: no fork() on Windows, so the %d cases ran with nothing"
         " failed only\n",
         cases);
#endif
  printf("%s alloc: %ld of DAQP's allocations failed in turn over %d cases:"
         " %ld refused, %ld no success, %ld right, %ld crashed in setup,"
         " %ld wrong\n",
         perturb ? (failed ? "ok   (moved)" : "FAIL (missed)")
                 : (failed ? "FAIL" : "ok  "),
         positions, cases, tally[REFUSED], tally[NO_SUCCESS], tally[RIGHT],
         tally[0], tally[WRONG]);
  return perturb ? (failed ? 0 : 1) : (failed ? 1 : 0);
}
