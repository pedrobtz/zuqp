/* A port of generate_test_QP() and generate_test_QP_eq() from DAQP's Julia
 * tests (interfaces/daqp-julia/test/utils.jl at v0.12.1, MIT licence,
 * Copyright (c) 2022 darnstrom; see inst/COPYRIGHTS), with the
 * multipliers of the known solution kept. The construction, in the
 * Julia's words: transform the QP to an LDP with T = L Q' (L diagonal, Q
 * orthogonal), so that u = T (x + v) and H = T'T, f = T'v; choose the
 * active constraints and nonnegative multipliers of
 * min ||u||^2  s.t.  dlower <= M u <= dupper; make the rest feasible with
 * a gap; and map back to x. */
#include "generate.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "zqp_daqp.h"

void zqp_rng_seed(zqp_rng *rng, uint64_t seed) { rng->state = seed; }

static uint64_t splitmix64(zqp_rng *rng) {
  uint64_t z = (rng->state += UINT64_C(0x9E3779B97F4A7C15));
  z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
  return z ^ (z >> 31);
}

double zqp_runif(zqp_rng *rng) {
  return (double)(splitmix64(rng) >> 11) * (1.0 / 9007199254740992.0);
}

double zqp_rnorm(zqp_rng *rng) {
  /* Box-Muller; 1 - u is in (0, 1], so the logarithm is finite. */
  const double pi = 3.14159265358979323846;
  double u1 = 1.0 - zqp_runif(rng), u2 = zqp_runif(rng);
  return sqrt(-2.0 * log(u1)) * cos(2.0 * pi * u2);
}

/* An n x n orthogonal matrix (row-major): the Q of a QR factorisation of a
 * standard normal matrix, by modified Gram-Schmidt run twice. */
static void random_orthogonal(zqp_rng *rng, int n, double *Q) {
  int i, j, k, pass;
  for (i = 0; i < n * n; i++) Q[i] = zqp_rnorm(rng);
  for (j = 0; j < n; j++) {
    for (pass = 0; pass < 2; pass++) {
      for (k = 0; k < j; k++) {
        double dot = 0;
        for (i = 0; i < n; i++) dot += Q[i * n + k] * Q[i * n + j];
        for (i = 0; i < n; i++) Q[i * n + j] -= dot * Q[i * n + k];
      }
    }
    {
      double nrm = 0;
      for (i = 0; i < n; i++) nrm += Q[i * n + j] * Q[i * n + j];
      nrm = sqrt(nrm);
      for (i = 0; i < n; i++) Q[i * n + j] /= nrm;
    }
  }
}

static void shuffle(zqp_rng *rng, int *v, int m) {
  int i;
  for (i = 0; i < m; i++) v[i] = i;
  for (i = m - 1; i > 0; i--) {
    int j = (int)(zqp_runif(rng) * (i + 1)), t = v[i];
    v[i] = v[j];
    v[j] = t;
  }
}

int zqp_generate_qp(zqp_rng *rng, int n, int m, int ms, int n_active,
                    int n_eq, double kappa, zqp_test_qp *qp) {
  int i, j, k, n_up, n_low;
  double *e, *Q, *T, *Tinv, *M, *Ma, *lam_a, *u, *v, *dup, *dlo, *Mu, *r;
  int *perm, *eq_rows;
  if (n < 2 || ms < 0 || ms > n || m < ms || n_active < 0 || n_active > n ||
      n_active > m || n_eq < 0 || n_eq > n_active || kappa < 1)
    return -1;
  memset(qp, 0, sizeof(*qp));
  qp->n = n;
  qp->m = m;
  qp->ms = ms;
  qp->kappa = kappa;
  qp->n_active = n_active;
  qp->n_eq = n_eq;
  qp->H = calloc((size_t)n * n, sizeof(double));
  qp->f = calloc((size_t)n, sizeof(double));
  qp->A = calloc((size_t)(m - ms) * n + 1, sizeof(double));
  qp->bupper = calloc((size_t)m, sizeof(double));
  qp->blower = calloc((size_t)m, sizeof(double));
  qp->sense = calloc((size_t)m, sizeof(int));
  qp->x = calloc((size_t)n, sizeof(double));
  qp->lam = calloc((size_t)m, sizeof(double));
  e = calloc((size_t)n, sizeof(double));
  Q = calloc((size_t)n * n, sizeof(double));
  T = calloc((size_t)n * n, sizeof(double));
  Tinv = calloc((size_t)n * n, sizeof(double));
  M = calloc((size_t)m * n, sizeof(double));
  Ma = calloc((size_t)n_active * n + 1, sizeof(double));
  lam_a = calloc((size_t)n_active + 1, sizeof(double));
  u = calloc((size_t)n, sizeof(double));
  v = calloc((size_t)n, sizeof(double));
  dup = calloc((size_t)m, sizeof(double));
  dlo = calloc((size_t)m, sizeof(double));
  Mu = calloc((size_t)m, sizeof(double));
  r = calloc((size_t)n, sizeof(double));
  perm = calloc((size_t)m, sizeof(int));
  eq_rows = calloc((size_t)n_active + 1, sizeof(int));

  /* Eigenvalues with cond(H) = kappa, and T = diag(sqrt(e)) Q',
   * Tinv = Q diag(1 / sqrt(e)), H = T'T = Q diag(e) Q'. */
  e[0] = 1;
  e[1] = kappa;
  for (i = 2; i < n; i++) e[i] = 1 + (kappa - 1) * zqp_runif(rng);
  random_orthogonal(rng, n, Q);
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      T[i * n + j] = sqrt(e[i]) * Q[j * n + i];
      Tinv[i * n + j] = Q[i * n + j] / sqrt(e[j]);
    }
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      double s = 0;
      for (k = 0; k < n; k++) s += T[k * n + i] * T[k * n + j];
      qp->H[i * n + j] = s;
    }
  /* Symmetric to the last bit, as a solver may assume. */
  for (i = 0; i < n; i++)
    for (j = 0; j < i; j++) qp->H[j * n + i] = qp->H[i * n + j];

  /* M: the simple bounds' rows of Tinv, then random rows. */
  for (i = 0; i < ms; i++)
    for (j = 0; j < n; j++) M[i * n + j] = Tinv[i * n + j];
  for (i = ms; i < m; i++)
    for (j = 0; j < n; j++) M[i * n + j] = zqp_rnorm(rng);

  /* The active sets, upper and lower, and multipliers lam >= 0. */
  shuffle(rng, perm, m);
  n_up = (int)(zqp_runif(rng) * (n_active + 1));
  n_low = n_active - n_up;
  for (k = 0; k < n_active; k++) {
    double sgn = k < n_up ? 1 : -1;
    lam_a[k] = zqp_runif(rng);
    for (j = 0; j < n; j++) Ma[k * n + j] = sgn * M[perm[k] * n + j];
  }
  /* u = -Ma' lam and d_a = Ma u: the active rows hold with equality. */
  for (j = 0; j < n; j++) {
    double s = 0;
    for (k = 0; k < n_active; k++) s -= Ma[k * n + j] * lam_a[k];
    u[j] = s;
  }
  for (i = 0; i < m; i++) {
    double s = 0;
    for (j = 0; j < n; j++) s += M[i * n + j] * u[j];
    Mu[i] = s;
  }
  for (k = 0; k < n_active; k++) {
    int row = perm[k];
    if (k < n_up) {
      dup[row] = Mu[row];
      dlo[row] = dup[row] - (0.01 + zqp_runif(rng));
    } else {
      dlo[row] = Mu[row];
      dup[row] = dlo[row] + (0.01 + zqp_runif(rng));
    }
  }
  for (k = n_active; k < m; k++) {
    int row = perm[k];
    dup[row] = Mu[row] + (0.01 + zqp_runif(rng));
    dlo[row] = Mu[row] - (0.01 + zqp_runif(rng));
  }

  /* Back to x: f = T'v, x = Tinv (u - v), A = M[ms:] T, b = d - M v. */
  for (j = 0; j < n; j++) v[j] = zqp_rnorm(rng);
  for (j = 0; j < n; j++) {
    double s = 0;
    for (k = 0; k < n; k++) s += T[k * n + j] * v[k];
    qp->f[j] = s;
  }
  for (j = 0; j < n; j++) r[j] = u[j] - v[j];
  for (i = 0; i < n; i++) {
    double s = 0;
    for (j = 0; j < n; j++) s += Tinv[i * n + j] * r[j];
    qp->x[i] = s;
  }
  for (i = ms; i < m; i++)
    for (j = 0; j < n; j++) {
      double s = 0;
      for (k = 0; k < n; k++) s += M[i * n + k] * T[k * n + j];
      qp->A[(i - ms) * n + j] = s;
    }
  for (i = 0; i < m; i++) {
    double s = 0;
    for (j = 0; j < n; j++) s += M[i * n + j] * v[j];
    qp->bupper[i] = dup[i] - s;
    qp->blower[i] = dlo[i] - s;
  }

  /* The multipliers in DAQP's signs. */
  for (k = 0; k < n_active; k++)
    qp->lam[perm[k]] = k < n_up ? lam_a[k] : -lam_a[k];
  (void)n_low;

  /* Equalities: n_eq of the active constraints, general rows first,
   * collapsed onto their active side. lam keeps its sign, which an
   * equality allows. */
  {
    int n_rows = 0, pass;
    for (pass = 0; pass < 2 && n_rows < n_eq; pass++)
      for (k = 0; k < n_active && n_rows < n_eq; k++) {
        int row = perm[k];
        if ((pass == 0) == (row >= ms)) eq_rows[n_rows++] = row;
      }
    for (k = 0; k < n_rows; k++) {
      int row = eq_rows[k];
      if (qp->lam[row] > 0)
        qp->blower[row] = qp->bupper[row];
      else
        qp->bupper[row] = qp->blower[row];
      qp->sense[row] = DAQP_ACTIVE + DAQP_IMMUTABLE;
    }
  }

  {
    double quad = 0, lin = 0;
    for (i = 0; i < n; i++) {
      double s = 0;
      for (j = 0; j < n; j++) s += qp->H[i * n + j] * qp->x[j];
      quad += qp->x[i] * s;
      lin += qp->f[i] * qp->x[i];
    }
    qp->fval = 0.5 * quad + lin;
  }

  free(e);
  free(Q);
  free(T);
  free(Tinv);
  free(M);
  free(Ma);
  free(lam_a);
  free(u);
  free(v);
  free(dup);
  free(dlo);
  free(Mu);
  free(r);
  free(perm);
  free(eq_rows);
  return 0;
}

void zqp_free_test_qp(zqp_test_qp *qp) {
  free(qp->H);
  free(qp->f);
  free(qp->A);
  free(qp->bupper);
  free(qp->blower);
  free(qp->sense);
  free(qp->x);
  free(qp->lam);
  memset(qp, 0, sizeof(*qp));
}

/* Row i of [I 0; A] times x. */
static double row_times(const zqp_test_qp *qp, int i, const double *x) {
  int j, n = qp->n;
  double s = 0;
  if (i < qp->ms) return x[i];
  for (j = 0; j < n; j++) s += qp->A[(i - qp->ms) * n + j] * x[j];
  return s;
}

zqp_kkt zqp_kkt_residuals(const zqp_test_qp *qp, const double *x,
                          const double *lam) {
  int i, j, n = qp->n, m = qp->m;
  double scale_g = 1, scale_b = 1;
  zqp_kkt out = {0, 0, 0};
  double *g = calloc((size_t)n, sizeof(double));
  /* g = H x + f + [I 0; A]' lam */
  for (i = 0; i < n; i++) {
    double s = qp->f[i];
    for (j = 0; j < n; j++) s += qp->H[i * n + j] * x[j];
    g[i] = s;
    if (fabs(qp->f[i]) > scale_g) scale_g = fabs(qp->f[i]);
  }
  for (i = 0; i < m; i++) {
    if (i < qp->ms) {
      g[i] += lam[i];
    } else {
      for (j = 0; j < n; j++) g[j] += qp->A[(i - qp->ms) * n + j] * lam[i];
    }
    if (fabs(qp->bupper[i]) > scale_b) scale_b = fabs(qp->bupper[i]);
    if (fabs(qp->blower[i]) > scale_b) scale_b = fabs(qp->blower[i]);
  }
  for (i = 0; i < n; i++)
    if (fabs(g[i]) / scale_g > out.stationarity)
      out.stationarity = fabs(g[i]) / scale_g;
  for (i = 0; i < m; i++) {
    double r = row_times(qp, i, x), viol = 0, gap = 0;
    if (r > qp->bupper[i]) viol = r - qp->bupper[i];
    if (r < qp->blower[i]) viol = qp->blower[i] - r;
    if (viol / scale_b > out.infeasibility) out.infeasibility = viol / scale_b;
    if (lam[i] > 0) gap = fabs(qp->bupper[i] - r);
    if (lam[i] < 0) gap = fabs(r - qp->blower[i]);
    if (gap / scale_b > out.complementarity) out.complementarity = gap / scale_b;
  }
  free(g);
  return out;
}
