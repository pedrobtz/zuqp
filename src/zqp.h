/* zqp.h: the problem and outcome that zuqp's C files pass between them.
 *
 * Plain C, with no R header, so that zqp_run.c, which owns DAQP's memory
 * while it solves, can include it and still include none of R's headers
 * (design sections 9 and 12): a file that cannot call the R API cannot
 * longjmp out of a solve and leave DAQP's memory behind. */
#ifndef ZQP_H
#define ZQP_H

#include "zqp_daqp.h"

/* A problem as DAQP reads it (design section 6), in buffers zqp_pack.c
 * fills from R's vectors with R_alloc(), which R frees when the .Call
 * returns, also after an error. DAQP never keeps a pointer into them past
 * the solve. */
typedef struct {
  int n;          /* variables */
  int m;          /* constraints: n bounds, then the rows of A */
  int ms;         /* simple bounds: always n (D11) */
  double *H;      /* n x n, or NULL for a linear program */
  double *f;      /* n; zeros when f = NULL, never a null pointer (D22) */
  double *A;      /* (m - n) x n, row-major (D3); NULL when m == n */
  double *blower; /* m: [lower; bl], -DAQP_INF where unbounded */
  double *bupper; /* m: [upper; bu], DAQP_INF where unbounded */
  int *sense;     /* m: DAQP_ACTIVE + DAQP_IMMUTABLE for an equality,
                     DAQP_BINARY for a binary bound or row (D17) */
  int has_binary; /* 1 when a constraint is binary: DAQP's branch and bound
                     solves it, and D16 and D18 apply */
  int polish;     /* zuqp's own setting (D20), not DAQP's */
  int f_exp;      /* f holds the caller's costs times 2^f_exp, what DAQP is
                     given: an LP whose costs are all below 1 in size,
                     scaled by zqp_form_costs() (D23, zuqp#31); and for a
                     QP that DAQP would take as diagonal, H too (zuqp#47),
                     whose f is formed from f_user under exact
                     regularisation; 0 for any other problem */
  double user_eps_prox; /* the caller's eps_prox: settings.eps_prox is it,
                     or, for a QP whose costs dwarf its curvature over its
                     box, DAQP's automatic size made positive, so that DAQP
                     solves it by proximal iterations (zqp_form_prox(),
                     zuqp#50, zuqp#52) */
  double user_eta_prox; /* the caller's eta_prox: settings.eta_prox is it,
                     or, for a QP with costs below 1 in size and the
                     automatic eta, an explicit eta relative to the costs
                     (zqp_form_eta(), zuqp#42) */
  double user_fval_bound, user_abs_subopt; /* the caller's fval_bound and
                     abs_subopt; `settings` holds them times 2^f_exp */
  double *reg;    /* n, or NULL: exact regularisation of a QP's binary bounds
                     (zuqp#35), allocated with f_user when H is given and a
                     bound is binary. reg[i] is what was added to H's
                     diagonal for binary i, whose row of the caller's H is
                     zero, and 0 for every other variable */
  double *f_user; /* n, with reg: the caller's costs, from which f is formed
                     (zqp_form_costs()) */
  double reg_const; /* the sum of reg[i] l_i u_i / 2 over the binaries: DAQP's
                     objective is the caller's less it, on their sides */
  DAQPSettings settings;
} zqp_problem;

/* The costs DAQP is given, from the caller's (D23 and zuqp#35). For a QP
 * with exact regularisation (p->reg), f[i] is f_user[i] - reg[i] (l_i + u_i)
 * / 2, so that DAQP minimises the caller's objective plus reg[i]/2 (x_i -
 * l_i)(x_i - u_i), which is 0 at both sides; reg_const is the constant that
 * term leaves, which DAQP is given as its fval_offset (zuqp#58,
 * zqp_fval_offset()). Otherwise this is
 * D23 (design section 8, zuqp#31): DAQP stops its proximal iterations on an
 * absolute test, so an LP whose costs are small comes back "optimal" at a
 * point that is not. The caller's costs are read in p->f and, when H is NULL
 * and 0 < max|f| < 1, multiplied by the power of two 2^k that puts max|f| in
 * [1, 2), k at most ZQP_MAX_F_EXP; p->f_exp is k (0 when nothing is scaled)
 * and the settings' fval_bound and abs_subopt are the caller's times 2^k, in
 * the units of the problem DAQP solves. A power of two loses no bit, so
 * ldexp(f, -k) is the caller's f exactly. Plain C. */
#define ZQP_MAX_F_EXP 1023 /* DBL_MAX_EXP - 1: 2^k is a finite double */
void zqp_form_costs(zqp_problem *p);
/* zuqp#58: the constant DAQP's objective lacks, in its units: under exact
 * regularisation reg_const times 2^f_exp, 0 otherwise. DAQP's own objective
 * is then the caller's less it, so it goes to DAQP as work->fval_offset,
 * which bnb.c subtracts (daqp_bnb_offset()) wherever the tree reads J:
 * rel_subopt and abs_subopt are then relative to the caller's J. A public
 * field of DAQP's workspace, not a patch (D19); setup zeroes it (api.c), so
 * it is set before every solve (zqp_daqp_solve()). Plain C. */
double zqp_fval_offset(const zqp_problem *p);

/* zuqp#47: DAQP takes H as diagonal when every off-diagonal entry is at
 * most zero_tol in size (utils.c:420), in absolute terms, and drops them.
 * So for a QP whose off-diagonal entries are all at most settings.zero_tol,
 * one of them not 0, and whose entries of H and f are all below 1 in size,
 * zqp_form_costs() multiplies H and f (as formed) by the power of two 2^k
 * that puts the largest of them in [1, 2), k at most ZQP_MAX_F_EXP, with
 * fval_bound and abs_subopt; f_exp is k, and the objective (zqp_objective()) and the duals
 * are the caller's again through ldexp(., -k), exactly. Any other QP is
 * untouched, to the bit. zqp_unscale_objective() undoes it in place (H, and
 * f without exact regularisation), exactly, and sets f_exp to 0, so that a
 * model's update can write the caller's values and form them again. Plain
 * C. */
void zqp_unscale_objective(zqp_problem *p);

/* zuqp#42: the eta_prox DAQP is given. DAQP's automatic eta (negative
 * eta_prox, daqp_prox.c:89-101) bounds a QP's stationarity residual by
 * DAQP_AUTO_ETA_CAP, 1e-6, in absolute terms (tol_stat = eta / eps,
 * daqp_prox.c:211): scaled up for max|f| above 1e4 but never down. For a QP
 * (H given) with the automatic eta and 0 < max|f| < 1, settings.eta_prox is
 * DAQP's automatic value (1e-6, or 0.1 dual_tol when dual_tol is not DAQP's
 * default and that is smaller) times max(max|f|, floor), where the floor is
 * ZQP_ETA_FLOOR times H's largest diagonal entry in size times the largest
 * finite size of a variable's bound (and 1): rounding in H x, so that the
 * stop stays reachable. When that maximum is 1 or more, DAQP's automatic eta
 * is no tighter, and it is left to DAQP. Otherwise, an LP or a set eta,
 * settings.eta_prox is user_eta_prox. zqp_form_costs() calls it, and so do
 * zqp_fix_binaries() and a model's update of H or the bounds. Plain C. */
#define ZQP_ETA_FLOOR 1e-10
void zqp_form_eta(zqp_problem *p);

/* zuqp#50, zuqp#52: kappa = max|f_j| / (max|H_jj| * b), b the largest size
 * of a bound and at least 1, is how far a QP's costs dwarf its curvature
 * over its box. Above ZQP_PROX_RATIO the QP is all but an LP to DAQP:
 * forming its LDP subtracts numbers of size max|f| / H from each other to
 * get x, so x loses about kappa times the rounding (1e-14 kappa, measured),
 * and DAQP called points off their constraints optimal. When kappa is
 * above ZQP_PROX_RATIO, every variable has two finite bounds and the
 * caller's eps_prox is automatic (negative), settings.eps_prox is
 * -user_eps_prox, DAQP's own size made positive, which regularises every
 * direction (utils.c:395): DAQP solves the problem by proximal-point
 * iterations on a well-conditioned factor, and D23's check, or for a branch
 * and bound the re-solve, covers the result. Binaries are included: a
 * binary's sides are finite, and a branch and bound of such a QP was wrong
 * in the same way. f and H are read as DAQP is given them (exact
 * regularisation and zuqp#47's scaling included, which leave kappa as it
 * is). Any other problem's eps_prox is user_eps_prox, to the bit.
 * zqp_form_costs() calls it last, and so does zqp_fix_binaries(), for the
 * leaf. Plain C. */
#define ZQP_PROX_RATIO 1e7
void zqp_form_prox(zqp_problem *p);

/* Exact regularisation (zuqp#35, D18 as amended): DAQP's branch and bound
 * regularises a singular H with fixed weights and branches on that problem,
 * so a binary with no curvature biases the choice between its sides. Each
 * binary bound whose row and column of H are zero takes delta, H's largest
 * diagonal entry, on its diagonal (reg[i] = delta; 0 for the rest), and
 * zqp_form_costs() moves f to match. p->H holds the caller's H on entry.
 * Nothing is done without p->reg, nor when delta is 0 (H has no curvature to
 * borrow a scale from). Plain C. */
void zqp_regularise_binaries(zqp_problem *p);
/* zuqp#68, a one-shot solve's only: delta_j capped at 2^26 |f_j| / |(l_j +
 * u_j) / 2|, so that the linear part delta (l + u) / 2 keeps the binary's
 * own cost to 2^-26 of itself, and the binary not regularised when the
 * cap is below 1e-8; then the costs formed again. A model is not capped:
 * a later f would need a new delta, and so a new factor (design section
 * 11). Plain C. */
void zqp_cap_regularisation(zqp_problem *p);

/* The caller's objective, 1/2 x'Hx + f'x, at x: D23's scaling undone with
 * ldexp(), and exact regularisation's terms left out, so that it is the
 * objective of the problem as given. */
double zqp_objective(const zqp_problem *p, const double *x);

/* The re-solve check (zuqp#35, D18 as amended). zqp_fix_binaries() writes
 * into q the problem p with each binary bound and row fixed, as an equality,
 * at the side nearer to x (the lower one on a tie), its other constraints as
 * they are, no binaries and fval_bound DAQP_INF: the caller's leaf, without
 * exact regularisation. On entry q's blower, bupper and sense are arrays of
 * length m the caller owns, and q's H one of n * n and q's f one of n when
 * p->reg is set, for the caller's H and, when p->f_exp is above 0 (zuqp#47),
 * the caller's costs times 2^f_exp; everything else is p's (H or f_user, f
 * and A are shared, which the solve only reads). The gap
 * is (J(x_bnb) - J(x_re)) over the objective's terms, the larger of
 * sum |f_j x_j| + sum |H_ij x_i x_j| / 2 at the two points, in the caller's
 * units (zqp_objective()), with a floor of sum |f_j| min(1, max(|l_j|,
 * |u_j|)) over the variables with two finite bounds (zuqp#69), so that an
 * optimum at the origin, where every term is 0, is not measured against
 * rounding alone; 0 when every term and the floor are 0, NaN when not
 * finite. Past ZQP_BNB_TOL the re-solve beats the incumbent. Plain C. */
#define ZQP_BNB_TOL 1e-8
void zqp_fix_binaries(const zqp_problem *p, const double *x, zqp_problem *q);
/* zuqp#40: into r, the leaf q with constraint i fixed at `side`, its other
 * constraints as q's: r's blower and bupper are arrays of length m the
 * caller owns, and r's sense pointer is kept (its contents untouched);
 * everything else is q's. Its eta and eps_prox are formed from it
 * (zqp_form_eta(), zqp_form_prox()), as for any leaf. Plain C. */
void zqp_flip_leaf(const zqp_problem *q, int i, double side, zqp_problem *r);
double zqp_incumbent_gap(const zqp_problem *p, const double *x_bnb,
                         const double *x_re);

/* zuqp#40, the one-flip check: a leaf's multipliers bound every other leaf.
 * The optimal value V(b) of the leaf whose binaries are fixed at the sides
 * b is convex in b, and the leaf's multipliers are a subgradient: with
 * zuqp's sign (H x + f + lam = 0), V(b) >= V(b*) - lam'(b - b*) for every b.
 * So the leaf with binary i moved by step_i to its other side is at least
 * V(b*) - dec_i, dec_i = lam_i step_i, and every leaf is at least V(b*)
 * less the sum of the positive dec_i. zqp_leaf_bound() writes dec_i, in
 * the caller's units (lam is DAQP's, times 2^f_exp), into `dec` for each
 * binary bound and row of p that the leaf q fixes, 0 for every other
 * constraint, and returns that sum. zqp_leaf_tol() is what a leaf may be
 * better by and not count: ZQP_BNB_TOL of the objective's terms at x, plus
 * the caller's abs_subopt and rel_subopt times |J(x)|, the suboptimality a
 * branch and bound may already accept. zqp_leaf_beats() is 1 when the leaf
 * at y beats the one at x by more than ZQP_BNB_TOL of the larger of their
 * terms plus that suboptimality, and 0 otherwise or when not finite. Plain
 * C. */
double zqp_leaf_bound(const zqp_problem *p, const zqp_problem *q,
                      const double *lam, double *dec);
double zqp_leaf_tol(const zqp_problem *p, const double *x);
int zqp_leaf_beats(const zqp_problem *p, const double *x, const double *y);
/* zuqp#57: 1 when the leaf at y is worse than the one at x by more than
 * ZQP_KKT_TOL of y's terms plus the caller's suboptimality at x, and 0
 * otherwise or when not finite. A leaf whose point passes D23's own check
 * (ZQP_KKT_TOL) but not the leaf's (ZQP_BNB_TOL) is not certified, and yet
 * it cannot beat x when it is that much worse: neighbours() then counts it
 * as no better rather than unknown. Plain C. */
int zqp_leaf_worse(const zqp_problem *p, const double *x, const double *y);

/* The check of D23 on a result DAQP calls optimal on the proximal path: the
 * largest entry of H x + f + lam[0:n] + A' lam[n:m] over the largest term
 * it sums (every |H_ij x_j|, |f_j|, |lam_j| and every |A_ij lam_i|), 0 when
 * every term is 0, with `g` scratch of length n. It is 0 too when f and
 * every H_ij x_j are 0 (zuqp#62): the objective is then 0 at x, its
 * minimum, and the multipliers, all that is left to be relative to, are
 * what DAQP's working set left. Above ZQP_KKT_TOL the result is
 * optimal_inexact. Scale-free, so the same on the scaled problem as on the
 * caller's. Plain C. */
/* zuqp#60: the largest violation of a bound or row at x, over the largest
 * of 1, every finite side and every row's value, the scale the tests'
 * kkt_residuals() uses; NaN when a row's value is not finite. A success
 * past primal_tol is optimal_inexact: DAQP's proximal stop is a step test,
 * and with costs that dwarf H it stopped off the feasible set. Plain C. */
double zqp_primal_violation(const zqp_problem *p, const double *x);

/* For an LP (H NULL) the check is per variable (zuqp#67): the largest
 * |g_j| over the largest term of variable j's own row, floored at 1e-11 of
 * the problem's largest term (zqp_scale.c). */
/* zuqp#63: 1 when the n by n H is positive semidefinite to ZQP_PSD_TOL of
 * max|H_ij|, by Cholesky with diagonal pivoting of a copy in `w` (n * n):
 * a pivot at or below the tolerance ends it, and the rest must then be
 * within the tolerance of 0. DAQP refuses an indefinite H only with
 * eps_prox = 0; on its proximal path it solves one. Plain C. */
#define ZQP_PSD_TOL 1e-10
int zqp_psd(const double *H, int n, double *w);

#define ZQP_KKT_TOL 1e-4
double zqp_relative_stationarity(const zqp_problem *p, const double *x,
                                 const double *lam, double *g);

/* Whether rho, from zqp_relative_stationarity(), passes D23's check: at most
 * ZQP_KKT_TOL for a solve, and at most ZQP_BNB_TOL for the re-solve of a
 * branch and bound's leaf (leaf = 1, zuqp#40), whose point is the one
 * reported and whose gap is compared at ZQP_BNB_TOL, so it must be that
 * accurate too. NaN fails. Plain C. */
int zqp_kkt_passes(double rho, int leaf);

/* What a one-shot solve leaves, read from DAQP's workspace before it is
 * freed. The arrays are R_alloc()ed by the caller. */
typedef struct {
  int setup_flag;    /* setup_daqp_main()'s return value */
  int exitflag;      /* DAQP's exit flag: the setup's when it failed */
  int iterations;
  int nodes;
  int n_prox;        /* of the problem DAQP solved, the eliminated one when
                        equality elimination ran (D19) */
  int reduced;       /* 1 when equality elimination ran */
  double solve_time; /* seconds */
  double setup_time; /* seconds */
  double *x;         /* n: DAQP's primal point, before the snap (D20) */
  double *lam;       /* m: DAQP's signed multipliers (D16) */
  int *active;       /* m: 1 for a constraint in the final working set */
  int *lower;        /* m: 1 when it is active at its lower side */
  int polished;      /* 1 when zqp_polish() replaced x and lam */
} zqp_outcome;

/* Polish (D20, design section 8): the KKT system of the final working set
 * solved again with the original H, for the free variables and the
 * multipliers of the active rows, every active bound held at its side.
 * out->x (snapped) and out->lam are replaced only when the polished point
 * is feasible to within primal_tol, its multipliers have their sides' signs
 * and its KKT residual is no larger; returns 1 then, 0 otherwise. `work`
 * holds at least zqp_polish_work_size() doubles and `iwork`
 * zqp_polish_iwork_size() ints, allocated by the caller for this `out`.
 * Plain C: it calls neither R nor DAQP. */
double zqp_polish_work_size(const zqp_problem *p, const zqp_outcome *out);
double zqp_polish_iwork_size(const zqp_problem *p, const zqp_outcome *out);
int zqp_polish(const zqp_problem *p, zqp_outcome *out, double *work,
               int *iwork);

/* zuqp#38: DAQP checks none of its allocations (design section 11), and a
 * null work->v makes it solve with f taken as 0 and report the wrong point
 * as optimal. After setup_daqp_main() returns, zqp_daqp_allocated() checks
 * every array the setup should have made in `work` for `qp`; 0 when one is
 * missing. zuqp always passes f (D22), so v is always one of them. Its
 * caller then frees the workspace and returns ZQP_EXIT_NO_MEMORY, which is
 * no DAQP exit flag, as the setup's flag: R raises zuqp_alloc_error.
 * zqp_daqp_drop_v(k), for the tests only, makes the k-th call from now
 * (counted from 1; 0: none) first free work->v and set it to NULL, as a
 * failed allocation leaves it. */
#define ZQP_EXIT_NO_MEMORY (-100)
int zqp_daqp_allocated(DAQPWorkspace *work, const DAQPProblem *qp);
void zqp_daqp_drop_v(int k);

/* daqp_solve(), with work->fval_offset set to `offset` (zuqp#58,
 * zqp_fval_offset()), and once more when it returns DAQP_EXIT_UNBOUNDED
 * (zuqp#56, zuqp#61). DAQP v0.12.1's proximal step can take a fixed or
 * otherwise blocked variable without curvature for a direction nothing
 * blocks, and report a boxed problem unbounded; the second solve starts
 * from the first's iterate, its proximal centre then on that face, and
 * finishes. A problem that is unbounded is so again. The counts and the
 * time are both solves'. Used by every solve: zqp_run_once(),
 * zqp_run_leaves() and zqp_model_solve(). Plain C (zqp_run.c). */
void zqp_daqp_solve(DAQPResult *res, DAQPWorkspace *work, double offset);

/* The one-shot path of D14: setup_daqp_main() with DAQP_UPDATE_unconstrained
 * and DAQP_UPDATE_eliminate, daqp_solve(), the outcome read, and DAQP's
 * memory freed in design section 12's order, all without returning to R.
 * A workspace setup left incomplete (zqp_daqp_allocated()) is freed, and
 * the outcome's setup and exit flags are ZQP_EXIT_NO_MEMORY. */
void zqp_run_once(zqp_problem *p, zqp_outcome *out);

/* zuqp#40: the k leaves one binary away from the leaf q, binary flip[j]
 * fixed at side[j] instead of q's side, solved in turn into outs[j]
 * (arrays of the caller's, as zqp_alloc_outcome() makes them). r is the
 * problem each is solved as (zqp_flip_leaf()): its blower, bupper and sense
 * are arrays of length m the caller owns. A QP's leaves share one DAQP
 * workspace: the first is set up warm from o's working set, q's own
 * solution, and each later one updates the sides and solves warm from the
 * last, with H factored again only when its eps_prox differs. An LP's are
 * solved by zqp_run_once() each, which measured faster. A setup DAQP
 * refuses is that leaf's exit flag. Everything DAQP allocates is freed
 * before this returns, so the caller may call R after it, and not between.
 * Returns ZQP_EXIT_NO_MEMORY when a setup left its workspace incomplete
 * (zqp_daqp_allocated()), the leaves after it unsolved; 1 otherwise.
 * Plain C (zqp_run.c). */
int zqp_run_leaves(const zqp_problem *q, const zqp_outcome *o,
                   const int *flip, const double *side, int k,
                   zqp_problem *r, zqp_outcome *outs);

/* What a solve left in `work` and `res`, into `out`: the exit flag, the
 * counters, the final working set of the m constraints, and n_prox of the
 * problem DAQP solved (D19). One-shot solves and models share it. */
void zqp_read_outcome(const DAQPWorkspace *work, const DAQPResult *res, int m,
                      zqp_outcome *out);

/* A model (design sections 7 and 12): the problem it holds and DAQP's
 * workspace, behind one external pointer whose finalizer frees both. Every
 * array is the model's own copy, allocated with calloc() and freed with
 * free(), never an R vector, so R's copy-on-modify cannot change what DAQP
 * reads (design section 4). */
typedef struct {
  zqp_problem p;      /* the current problem: n, m, ms, H (NULL for an LP),
                         f, row-major A, the sides, and p.sense, the sense
                         setup reads (equalities, D12); p.settings is the
                         workspace's settings, which zuqp owns */
  DAQPProblem qp;     /* DAQP's view of p; once set up, qp.sense is
                         work.sense, so updates keep the working set (D12) */
  DAQPWorkspace work; /* set up when `ready` */
  int lp;             /* made with H = NULL: H cannot be updated (zuqp#19) */
  int ready;          /* 1 once DAQP's setup succeeded; 0 after a setup it
                         refused, which the next update or solve redoes */
  int solves;         /* qp_solve_model() calls, for format() */
  int last_code;      /* the last solve's exit flag */
} zqp_model;

/* zqp_model.c's plain-C half, zqp_model_run.c, where DAQP's calls are: */

/* A zeroed model, or NULL when calloc() fails. */
zqp_model *zqp_model_alloc(void);
/* For the tests only: the k-th allocation of the next model, counted from
 * zqp_model_alloc()'s, fails (0: none); only the next model is armed. */
void zqp_model_fail_alloc(int k);
/* Copies `src` into the model's own arrays; 0 when an allocation fails,
 * with what was allocated already recorded in the model for
 * zqp_model_free(). */
int zqp_model_init(zqp_model *mdl, const zqp_problem *src);
/* DAQP's setup of the model's problem: its flag (negative when DAQP
 * refused it, and then the model is not ready). */
int zqp_model_setup(zqp_model *mdl, double *setup_time);
/* daqp_update_ldp() with `mask`, the DAQP_UPDATE_ bits of what changed in
 * mdl->p (design section 7), or the setup, when the model is not ready:
 * DAQP's flag. */
int zqp_model_update(zqp_model *mdl, int mask);
/* A solve, warm from the last working set, into `out` (whose buffers the
 * caller allocated for p's n and m). */
void zqp_model_solve(zqp_model *mdl, zqp_outcome *out);
/* Frees DAQP's workspace in design section 12's order, then the arrays and
 * the model; NULL is a no-op. */
void zqp_model_free(zqp_model *mdl);

#endif /* ZQP_H */
