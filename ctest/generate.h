/* Convex QPs with a known solution, for ctest/: a port of
 * generate_test_QP() and generate_test_QP_eq() from DAQP's Julia tests
 * (interfaces/daqp-julia/test/utils.jl at v0.12.1, MIT licence, Copyright
 * (c) 2022 darnstrom; see inst/COPYRIGHTS). */
#ifndef ZQP_GENERATE_H
#define ZQP_GENERATE_H

#include <stdint.h>

/* splitmix64, so that a seed gives the same problems on every platform
 * (the C library's rand() differs between them, and zuqp links none). */
typedef struct {
  uint64_t state;
} zqp_rng;

void zqp_rng_seed(zqp_rng *rng, uint64_t seed);
double zqp_runif(zqp_rng *rng); /* in [0, 1) */
double zqp_rnorm(zqp_rng *rng);

/* min 1/2 x'Hx + f'x  s.t.  blower <= [x[0..ms-1]; A x] <= bupper, as
 * DAQPProblem takes it: H is n x n, A is (m - ms) x n in row-major order,
 * the first ms constraints bound the first ms variables. x is the solution
 * and lam its multipliers in DAQP's sign convention (positive on an active
 * upper side, negative on an active lower side, 0 when inactive), so that
 * H x + f + [I 0; A]' lam = 0. */
typedef struct {
  int n, m, ms;
  double kappa; /* the condition number of H */
  double *H, *f, *A, *bupper, *blower;
  int *sense;
  double *x, *lam;
  double fval;
  int n_active, n_eq;
} zqp_test_qp;

/* n_active constraints active at the solution; n_eq of them (general rows
 * first) are then made equalities, bupper == blower with
 * sense ACTIVE + IMMUTABLE, as generate_test_QP_eq() does. Returns 0, or
 * -1 for arguments the construction cannot meet. */
int zqp_generate_qp(zqp_rng *rng, int n, int m, int ms, int n_active,
                    int n_eq, double kappa, zqp_test_qp *qp);
void zqp_free_test_qp(zqp_test_qp *qp);

/* The KKT residuals of (x, lam) for qp, each scaled by the size of the
 * data: stationarity, primal infeasibility, and the largest distance of a
 * constraint with nonzero lam from the side its sign names. */
typedef struct {
  double stationarity, infeasibility, complementarity;
} zqp_kkt;

zqp_kkt zqp_kkt_residuals(const zqp_test_qp *qp, const double *x,
                          const double *lam);

#endif /* ZQP_GENERATE_H */
