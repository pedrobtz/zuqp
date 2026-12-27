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
  int *sense;     /* m: DAQP_ACTIVE + DAQP_IMMUTABLE for an equality */
  DAQPSettings settings;
} zqp_problem;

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
} zqp_outcome;

/* The one-shot path of D14: setup_daqp_main() with DAQP_UPDATE_unconstrained
 * and DAQP_UPDATE_eliminate, daqp_solve(), the outcome read, and DAQP's
 * memory freed in design section 12's order, all without returning to R. */
void zqp_run_once(zqp_problem *p, zqp_outcome *out);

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
