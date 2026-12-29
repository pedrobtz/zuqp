/* zqp_pack.c: R's vectors into the problem DAQP reads (design sections 4
 * and 6), and DAQP's settings to and from R.
 *
 * R validates every argument first (R/qp-solve.R, R/settings.R); what is
 * checked here is what C needs to be safe whatever R passes: types,
 * lengths, and the sizes DAQP computes in int (design section 11). A
 * failure here is zuqp's own bug, a zuqp_internal_error. */
#include <limits.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

#include "zqp_r.h"

/* The largest n whose sizes DAQP's int arithmetic holds: its LDL factor
 * has (n + 1)(n + 2) / 2 entries, formed as an int product first
 * (allocate_daqp_workspace() in api.c), and (46340 + 1)(46340 + 2) is
 * past INT_MAX. Design section 11, zuqp#26. */
#define ZQP_MAX_N 46339

void zqp_raise_classes(const char *const *classes, int k,
                       const char *message) {
  SEXP cond = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SEXP cls = PROTECT(Rf_allocVector(STRSXP, k + 3));
  SEXP call;
  int i;
  SET_VECTOR_ELT(cond, 0, Rf_mkString(message));
  SET_VECTOR_ELT(cond, 1, R_NilValue);
  SET_STRING_ELT(names, 0, Rf_mkChar("message"));
  SET_STRING_ELT(names, 1, Rf_mkChar("call"));
  Rf_setAttrib(cond, R_NamesSymbol, names);
  for (i = 0; i < k; i++) SET_STRING_ELT(cls, i, Rf_mkChar(classes[i]));
  SET_STRING_ELT(cls, k, Rf_mkChar("zuqp_error"));
  SET_STRING_ELT(cls, k + 1, Rf_mkChar("error"));
  SET_STRING_ELT(cls, k + 2, Rf_mkChar("condition"));
  Rf_setAttrib(cond, R_ClassSymbol, cls);
  call = PROTECT(Rf_lang2(Rf_install("stop"), cond));
  Rf_eval(call, R_BaseEnv);
  UNPROTECT(4); /* not reached: stop() does not return */
}

void zqp_raise(const char *class_, const char *message) {
  zqp_raise_classes(&class_, class_ == NULL ? 0 : 1, message);
}

void zqp_alloc_error(void) {
  zqp_raise("zuqp_alloc_error",
            "DAQP could not allocate memory for the problem.");
}

static void internal(const char *what) {
  char message[256];
  snprintf(message, sizeof(message),
           "zuqp internal error: %s (please report it at "
           "https://github.com/pedrobtz/zuqp/issues)",
           what);
  zqp_raise("zuqp_internal_error", message);
}

/* ---------------------------------------------------------------------
 * Settings: every field of DAQPSettings at v0.12.1 (types.h), by name.
 * -------------------------------------------------------------------*/

typedef struct {
  const char *name;
  int is_int;
  size_t offset;
} zqp_field;

#define ZQP_REAL(f) {#f, 0, offsetof(DAQPSettings, f)}
#define ZQP_INT(f) {#f, 1, offsetof(DAQPSettings, f)}

/* In DAQPSettings's order. */
static const zqp_field fields[] = {
    ZQP_REAL(primal_tol), ZQP_REAL(dual_tol),     ZQP_REAL(zero_tol),
    ZQP_REAL(pivot_tol),  ZQP_REAL(progress_tol), ZQP_INT(cycle_tol),
    ZQP_INT(iter_limit),  ZQP_REAL(fval_bound),   ZQP_REAL(eps_prox),
    ZQP_REAL(eta_prox),   ZQP_REAL(rho_soft),     ZQP_REAL(rel_subopt),
    ZQP_REAL(abs_subopt), ZQP_REAL(sing_tol),     ZQP_REAL(refactor_tol),
    ZQP_REAL(time_limit), ZQP_REAL(w_soft),       ZQP_INT(eq_reduction),
    ZQP_INT(presolve)};

#define ZQP_N_FIELDS ((int)(sizeof(fields) / sizeof(fields[0])))

/* The element of list `s` named `name`, or NULL. */
static SEXP list_get(SEXP s, const char *name) {
  SEXP names = Rf_getAttrib(s, R_NamesSymbol);
  R_xlen_t i;
  if (TYPEOF(names) != STRSXP) return NULL;
  for (i = 0; i < XLENGTH(s); i++)
    if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0)
      return VECTOR_ELT(s, i);
  return NULL;
}

void zqp_pack_settings(SEXP s_settings, DAQPSettings *out) {
  int k;
  char what[128];
  if (TYPEOF(s_settings) != VECSXP)
    internal("the settings are not a list");
  /* DAQP's defaults first, so that no field is left unset; every one of
   * them is then overwritten from the list. */
  daqp_default_settings(out);
  for (k = 0; k < ZQP_N_FIELDS; k++) {
    SEXP v = list_get(s_settings, fields[k].name);
    char *at = (char *)out + fields[k].offset;
    if (v == NULL || XLENGTH(v) != 1 ||
        TYPEOF(v) != (fields[k].is_int ? INTSXP : REALSXP)) {
      snprintf(what, sizeof(what), "setting %s is missing or of the wrong type",
               fields[k].name);
      internal(what);
    }
    if (fields[k].is_int)
      *(int *)at = INTEGER(v)[0];
    else
      *(c_float *)at = REAL(v)[0];
  }
}

SEXP zqp_settings_list(const DAQPSettings *s) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, ZQP_N_FIELDS));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, ZQP_N_FIELDS));
  int k;
  for (k = 0; k < ZQP_N_FIELDS; k++) {
    const char *at = (const char *)s + fields[k].offset;
    SET_STRING_ELT(names, k, Rf_mkChar(fields[k].name));
    if (fields[k].is_int)
      SET_VECTOR_ELT(out, k, Rf_ScalarInteger(*(const int *)at));
    else
      SET_VECTOR_ELT(out, k, Rf_ScalarReal(*(const c_float *)at));
  }
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(2);
  return out;
}

/* daqp_default_settings() at the pin, for test-settings.R. */
SEXP zqp_default_settings_call(void) {
  DAQPSettings s;
  daqp_default_settings(&s);
  return zqp_settings_list(&s);
}

/* The struct DAQP would be given for `s_settings`, read back, so a test
 * can assert what arrived on DAQP's side. */
SEXP zqp_settings_roundtrip_call(SEXP s_settings) {
  DAQPSettings s;
  zqp_pack_settings(s_settings, &s);
  return zqp_settings_list(&s);
}

/* ---------------------------------------------------------------------
 * The problem.
 * -------------------------------------------------------------------*/

static void check_double(SEXP v, R_xlen_t length, const char *name) {
  char what[128];
  if (TYPEOF(v) != REALSXP || XLENGTH(v) != length) {
    snprintf(what, sizeof(what), "%s is not a double vector of length %.0f",
             name, (double)length);
    internal(what);
  }
}

static double *copy_double(SEXP v, R_xlen_t length) {
  double *out = (double *)R_alloc((size_t)(length > 0 ? length : 1),
                                  sizeof(double));
  if (length > 0) memcpy(out, REAL(v), (size_t)length * sizeof(double));
  return out;
}

/* A copy of `length` doubles already in C. */
static double *copy_double_buf(const double *v, R_xlen_t length) {
  double *out = (double *)R_alloc((size_t)(length > 0 ? length : 1),
                                  sizeof(double));
  if (length > 0) memcpy(out, v, (size_t)length * sizeof(double));
  return out;
}

/* R's +-Inf as DAQP's +-DAQP_INF (design section 6). R has refused NA,
 * NaN, a finite side at or beyond 1e30, +Inf as a lower side and -Inf as
 * an upper one. */
static double daqp_side(double v) {
  if (v == R_PosInf) return DAQP_INF;
  if (v == R_NegInf) return -DAQP_INF;
  return v;
}

/* zuqp's own setting, polish (D20): read apart from DAQP's fields, which
 * DAQPSettings holds and it does not. */
static int pack_polish(SEXP s_settings) {
  SEXP v = list_get(s_settings, "polish");
  if (v == NULL || TYPEOF(v) != LGLSXP || XLENGTH(v) != 1 ||
      LOGICAL(v)[0] == NA_LOGICAL)
    internal("setting polish is missing or of the wrong type");
  return LOGICAL(v)[0] != 0;
}

void zqp_pack_problem(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                      SEXP s_lower, SEXP s_upper, SEXP s_binary,
                      SEXP s_settings, zqp_problem *p) {
  R_xlen_t n, r = 0, i, j, nb = 0;
  char what[160];

  if (TYPEOF(s_lower) != REALSXP)
    internal("lower is not a double vector");
  n = XLENGTH(s_lower);
  if (n < 1) internal("the problem has no variable");
  if (n > ZQP_MAX_N) {
    snprintf(what, sizeof(what), "n = %.0f is past %d", (double)n,
             ZQP_MAX_N);
    internal(what);
  }
  check_double(s_upper, n, "upper");

  if (s_A != R_NilValue) {
    /* The dimensions are read before internal() can allocate, so that
     * nothing unprotected is live across it (rchk). */
    SEXP dim = Rf_getAttrib(s_A, R_DimSymbol);
    const int ok = TYPEOF(s_A) == REALSXP && TYPEOF(dim) == INTSXP &&
                   XLENGTH(dim) == 2 && INTEGER(dim)[1] == n;
    r = ok ? INTEGER(dim)[0] : 0;
    if (!ok) internal("A is not a double matrix with n columns");
  }
  /* r * n entries of A and n + r constraints, both indexed in int by
   * DAQP (design section 11). */
  if ((double)r * (double)n > INT_MAX || (double)n + (double)r > INT_MAX)
    internal("A has more entries or rows than DAQP's int can index");
  if (r > 0) {
    check_double(s_bl, r, "bl");
    check_double(s_bu, r, "bu");
  }
  if (s_binary != R_NilValue &&
      (TYPEOF(s_binary) != LGLSXP || XLENGTH(s_binary) != n + r))
    internal("binary is not a logical vector over the bounds and rows");

  p->n = (int)n;
  p->m = (int)(n + r);
  p->ms = (int)n;

  if (s_H == R_NilValue) {
    p->H = NULL;
  } else {
    check_double(s_H, n * n, "H");
    /* R symmetrised H, (H + t(H)) / 2, which is symmetric to the bit, so
     * its column-major layout is the row-major one DAQP reads. */
    p->H = copy_double(s_H, n * n);
  }

  if (s_f == R_NilValue) {
    /* Zeros, never a null pointer (D22): a workspace set up with f =
     * NULL has no v, and ignores a later f (zuqp#20). */
    p->f = (double *)R_alloc((size_t)n, sizeof(double));
    for (i = 0; i < n; i++) p->f[i] = 0;
  } else {
    check_double(s_f, n, "f");
    p->f = copy_double(s_f, n);
  }

  /* Row-major A (D3): R stores A column by column. */
  if (r > 0) {
    const double *a = REAL(s_A);
    p->A = (double *)R_alloc((size_t)(r * n), sizeof(double));
    for (i = 0; i < r; i++)
      for (j = 0; j < n; j++) p->A[i * n + j] = a[j * r + i];
  } else {
    p->A = NULL;
  }

  /* blower = [lower; bl], bupper = [upper; bu]: ms = n always (D11). */
  p->blower = (double *)R_alloc((size_t)(n + r), sizeof(double));
  p->bupper = (double *)R_alloc((size_t)(n + r), sizeof(double));
  p->sense = (int *)R_alloc((size_t)(n + r), sizeof(int));
  for (i = 0; i < n; i++) {
    p->blower[i] = daqp_side(REAL(s_lower)[i]);
    p->bupper[i] = daqp_side(REAL(s_upper)[i]);
  }
  for (i = 0; i < r; i++) {
    p->blower[n + i] = daqp_side(REAL(s_bl)[i]);
    p->bupper[n + i] = daqp_side(REAL(s_bu)[i]);
  }
  /* An equality, a bound or a row with equal sides, is ACTIVE +
   * IMMUTABLE, set explicitly as DAQP's C documentation does (design
   * section 6); everything else starts inactive. */
  for (i = 0; i < n + r; i++)
    p->sense[i] = p->blower[i] == p->bupper[i]
                      ? DAQP_ACTIVE + DAQP_IMMUTABLE
                      : 0;
  /* A binary bound or row is DAQP_BINARY (D17): x_i, or A_i x, takes one of
   * its two sides. R has refused an infinite side, which DAQP would relax,
   * and more binaries than variables, which DAQP's setup refuses (-6). One
   * with equal sides has one value to take, and is the equality it already
   * is. */
  if (s_binary != R_NilValue) {
    const int *b = LOGICAL(s_binary);
    for (i = 0; i < n + r; i++) {
      if (b[i] == NA_LOGICAL) internal("binary has NA");
      if (!b[i]) continue;
      if (p->blower[i] <= -DAQP_INF || p->bupper[i] >= DAQP_INF)
        internal("a binary bound or row has an infinite side");
      if (++nb > n) internal("more binary bounds and rows than variables");
      if (p->blower[i] != p->bupper[i]) p->sense[i] |= DAQP_BINARY;
    }
  }
  for (i = 0, nb = 0; i < n + r; i++) nb += (p->sense[i] & DAQP_BINARY) != 0;
  p->has_binary = nb > 0;

  zqp_pack_settings(s_settings, &p->settings);
  p->polish = pack_polish(s_settings);

  /* zuqp#35: a QP with binary bounds keeps the caller's costs apart, and a
   * binary with no curvature is regularised exactly (zqp_scale.c). */
  p->reg = NULL;
  p->f_user = NULL;
  p->reg_const = 0;
  for (i = 0, nb = 0; i < n; i++) nb += (p->sense[i] & DAQP_BINARY) != 0;
  if (p->H != NULL && nb > 0) {
    p->reg = (double *)R_alloc((size_t)n, sizeof(double));
    p->f_user = copy_double_buf(p->f, n);
    zqp_regularise_binaries(p);
  }

  /* D23: an LP with small costs is given to DAQP scaled, with the bound and
   * tolerance in the objective's units scaled with it; exact
   * regularisation's linear part and constant (zqp_scale.c). */
  p->user_fval_bound = p->settings.fval_bound;
  p->user_abs_subopt = p->settings.abs_subopt;
  /* zuqp#42: eta_prox relative to a QP's small costs (zqp_form_eta()). */
  p->user_eta_prox = p->settings.eta_prox;
  /* zuqp#50: a QP that is all but an LP is solved by proximal iterations
   * (zqp_form_prox()). */
  p->user_eps_prox = p->settings.eps_prox;
  zqp_form_costs(p);
}

void zqp_alloc_outcome(const zqp_problem *p, zqp_outcome *out) {
  int i;
  memset(out, 0, sizeof(*out));
  out->x = (double *)R_alloc((size_t)p->n, sizeof(double));
  out->lam = (double *)R_alloc((size_t)p->m, sizeof(double));
  out->active = (int *)R_alloc((size_t)p->m, sizeof(int));
  out->lower = (int *)R_alloc((size_t)p->m, sizeof(int));
  for (i = 0; i < p->n; i++) out->x[i] = 0;
  for (i = 0; i < p->m; i++) {
    out->lam[i] = 0;
    out->active[i] = 0;
    out->lower[i] = 0;
  }
}

/* The problem as DAQP would be given it, for test-mapping.R: what crosses
 * the boundary, read on DAQP's side of it, f and the settings scaled (D23)
 * and the exponent they were scaled by. */
SEXP zqp_test_pack_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                        SEXP s_lower, SEXP s_upper, SEXP s_binary,
                        SEXP s_settings) {
  zqp_problem p;
  const char *names[] = {"n",      "m",      "ms",    "H",
                         "f",      "A",      "blower", "bupper",
                         "sense",  "settings", "has_binary", "polish",
                         "f_exp",  "fval_offset"};
  SEXP out, nms, v;
  int i, r;
  zqp_pack_problem(s_H, s_f, s_A, s_bl, s_bu, s_lower, s_upper, s_binary,
                   s_settings, &p);
  r = p.m - p.n;
  out = PROTECT(Rf_allocVector(VECSXP, 14));
  nms = PROTECT(Rf_allocVector(STRSXP, 14));
  for (i = 0; i < 14; i++) SET_STRING_ELT(nms, i, Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nms);
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(p.n));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(p.m));
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(p.ms));
  if (p.H != NULL) {
    v = Rf_allocVector(REALSXP, (R_xlen_t)p.n * p.n);
    SET_VECTOR_ELT(out, 3, v);
    memcpy(REAL(v), p.H, (size_t)p.n * p.n * sizeof(double));
  }
  v = Rf_allocVector(REALSXP, p.n);
  SET_VECTOR_ELT(out, 4, v);
  memcpy(REAL(v), p.f, (size_t)p.n * sizeof(double));
  /* A as DAQP reads it: its row-major buffer, flat. */
  v = Rf_allocVector(REALSXP, (R_xlen_t)r * p.n);
  SET_VECTOR_ELT(out, 5, v);
  if (r > 0) memcpy(REAL(v), p.A, (size_t)r * p.n * sizeof(double));
  v = Rf_allocVector(REALSXP, p.m);
  SET_VECTOR_ELT(out, 6, v);
  memcpy(REAL(v), p.blower, (size_t)p.m * sizeof(double));
  v = Rf_allocVector(REALSXP, p.m);
  SET_VECTOR_ELT(out, 7, v);
  memcpy(REAL(v), p.bupper, (size_t)p.m * sizeof(double));
  v = Rf_allocVector(INTSXP, p.m);
  SET_VECTOR_ELT(out, 8, v);
  memcpy(INTEGER(v), p.sense, (size_t)p.m * sizeof(int));
  SET_VECTOR_ELT(out, 9, zqp_settings_list(&p.settings));
  SET_VECTOR_ELT(out, 10, Rf_ScalarLogical(p.has_binary));
  SET_VECTOR_ELT(out, 11, Rf_ScalarLogical(p.polish));
  SET_VECTOR_ELT(out, 12, Rf_ScalarInteger(p.f_exp));
  SET_VECTOR_ELT(out, 13, Rf_ScalarReal(zqp_fval_offset(&p)));
  UNPROTECT(2);
  return out;
}

/* ---------------------------------------------------------------------
 * zqp_prepare_fast()'s values (zuqp#33, R/qp-solve.R).
 * -------------------------------------------------------------------*/

/* A double vector of `length` finite entries. */
static int fast_finite(SEXP v, R_xlen_t length) {
  const double *x;
  R_xlen_t i;
  if (TYPEOF(v) != REALSXP || XLENGTH(v) != length) return 0;
  x = REAL(v);
  for (i = 0; i < length; i++)
    if (!R_FINITE(x[i])) return 0;
  return 1;
}

/* Two double vectors of `length` sides that zqp_sides() accepts as they
 * are: a lower side -Inf or finite, an upper side Inf or finite, a finite
 * side smaller in size than DAQP_INF, and lower at most upper. NaN fails
 * every comparison, so it fails here. */
static int fast_sides(SEXP s_lo, SEXP s_up, R_xlen_t length) {
  const double *lo, *up;
  R_xlen_t i;
  if (TYPEOF(s_lo) != REALSXP || XLENGTH(s_lo) != length) return 0;
  if (TYPEOF(s_up) != REALSXP || XLENGTH(s_up) != length) return 0;
  lo = REAL(s_lo);
  up = REAL(s_up);
  for (i = 0; i < length; i++) {
    if (!(lo[i] == R_NegInf || (lo[i] > -DAQP_INF && lo[i] < DAQP_INF)))
      return 0;
    if (!(up[i] == R_PosInf || (up[i] > -DAQP_INF && up[i] < DAQP_INF)))
      return 0;
    if (!(lo[i] <= up[i])) return 0;
  }
  return 1;
}

/* TRUE when H (or NULL) is finite and symmetric to the bit, f (or NULL)
 * and A (or NULL) are finite, and the sides, lower and upper then bl and
 * bu, are as zqp_sides() accepts them unchanged: the values
 * zqp_prepare_checked() would leave as they are. n is lower's length and r
 * bl's. FALSE for anything else, a type or a length other than R's
 * included, so that R takes the checked path. It signals nothing, and
 * allocates nothing but its value. */
SEXP zqp_fast_values_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_lower,
                          SEXP s_upper, SEXP s_bl, SEXP s_bu) {
  R_xlen_t n, r, i, j;
  if (TYPEOF(s_lower) != REALSXP || TYPEOF(s_bl) != REALSXP)
    return Rf_ScalarLogical(0);
  n = XLENGTH(s_lower);
  r = XLENGTH(s_bl);
  if (n < 1 || n > ZQP_MAX_N || r > INT_MAX) return Rf_ScalarLogical(0);
  if (s_H != R_NilValue) {
    const double *h;
    if (!fast_finite(s_H, n * n)) return Rf_ScalarLogical(0);
    h = REAL(s_H);
    /* -0 and 0 are equal, as R's H - t(H) == 0 has them. */
    for (j = 0; j < n; j++)
      for (i = j + 1; i < n; i++)
        if (h[i + j * n] != h[j + i * n]) return Rf_ScalarLogical(0);
  }
  if (s_f != R_NilValue && !fast_finite(s_f, n)) return Rf_ScalarLogical(0);
  if (s_A != R_NilValue && !fast_finite(s_A, r * n))
    return Rf_ScalarLogical(0);
  if (!fast_sides(s_lower, s_upper, n) || !fast_sides(s_bl, s_bu, r))
    return Rf_ScalarLogical(0);
  return Rf_ScalarLogical(1);
}
