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

#endif /* ZQP_H */
