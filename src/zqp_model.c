/* zqp_model.c: the .Call entry points of models (design sections 7 and 12,
 * D12, D19 and D22): qp_model(), qp_update(), qp_solve_model() and what
 * format() reads.
 *
 * One external pointer owns each model. It is made, with its finalizer,
 * before any native memory exists, and every allocation is stored in it at
 * once, so an R error at any point leaves nothing unowned; the finalizer
 * frees DAQP's workspace and the arrays. DAQP itself is called only from
 * zqp_model_run.c, which has no R headers: R allocates before or after
 * those calls, never during one, so the workspace R can see is always
 * consistent. */
#include <stdio.h>
#include <string.h>

#include "zqp_r.h"

/* Models made and freed in this process, for the owner test
 * (test-model-state.R, through zqp_test_model_counts). */
static int models_made = 0;
static int models_freed = 0;

/* The tag that marks a model's external pointer, so that another
 * package's pointer is never read as one. Symbols are never collected. */
static SEXP model_tag(void) {
  return Rf_install("zuqp_model");
}

static void model_finalizer(SEXP ptr) {
  zqp_model *mdl = (zqp_model *)R_ExternalPtrAddr(ptr);
  if (mdl == NULL) return;
  zqp_model_free(mdl);
  R_ClearExternalPtr(ptr);
  models_freed++;
}

static void invalid_model(const char *message) {
  const char *classes[] = {"zuqp_invalid_model", "zuqp_invalid_argument"};
  zqp_raise_classes(classes, 2, message);
}

/* The model behind `ptr`, checked before anything reads through it (D22):
 * an external pointer with a model's tag, and not null, as a model restored
 * by readRDS() or load() is. */
static zqp_model *model_of(SEXP ptr) {
  zqp_model *mdl;
  if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != model_tag())
    invalid_model("`m` is not a model made by qp_model(): its pointer is "
                  "not a model's.");
  mdl = (zqp_model *)R_ExternalPtrAddr(ptr);
  if (mdl == NULL)
    invalid_model("`m` has no workspace, as a model restored by readRDS() "
                  "or load() has none: rebuild it with qp_model().");
  return mdl;
}

static void internal(const char *what) {
  char message[256];
  snprintf(message, sizeof(message),
           "zuqp internal error: %s (please report it at "
           "https://github.com/pedrobtz/zuqp/issues)",
           what);
  zqp_raise("zuqp_internal_error", message);
}

/* DAQP refused a setup or update with `flag`, other than infeasible
 * (design section 10): `what`, the status and the flag, then `after`. */
static void setup_error(const char *what, int flag, const char *after) {
  char message[400];
  snprintf(message, sizeof(message), "%s: %s (DAQP exit flag %d).%s", what,
           zqp_status_name(flag), flag, after);
  zqp_raise("zuqp_setup_error", message);
}

/* qp_model(): the arguments as zqp_prepare() left them. */
SEXP zqp_model_new_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                        SEXP s_lower, SEXP s_upper, SEXP s_binary,
                        SEXP s_settings) {
  zqp_problem packed;
  zqp_model *mdl;
  SEXP ptr;
  int flag;

  /* Checked and packed into R_alloc() buffers as for qp_solve(): any error
   * here comes before native memory exists. */
  zqp_pack_problem(s_H, s_f, s_A, s_bl, s_bu, s_lower, s_upper, s_binary,
                   s_settings, &packed);

  /* The owner first, with its finalizer: both allocate, and may raise. */
  ptr = PROTECT(R_MakeExternalPtr(NULL, model_tag(), R_NilValue));
  R_RegisterCFinalizerEx(ptr, model_finalizer, TRUE);

  mdl = zqp_model_alloc();
  if (mdl == NULL)
    zqp_raise("zuqp_alloc_error",
              "zuqp could not allocate memory for the model.");
  R_SetExternalPtrAddr(ptr, mdl);
  models_made++;
  if (!zqp_model_init(mdl, &packed))
    zqp_raise("zuqp_alloc_error",
              "zuqp could not allocate memory for the model.");

  /* -1 is a status, as in qp_solve() (D19): the model is made, and its
   * solves report infeasible until an update DAQP accepts. */
  flag = zqp_model_setup(mdl, NULL);
  if (flag == ZQP_EXIT_NO_MEMORY) zqp_alloc_error();
  if (flag < 0 && flag != DAQP_EXIT_INFEASIBLE)
    setup_error("DAQP's setup refused the problem", flag, "");

  UNPROTECT(1);
  return ptr;
}

/* c(n, rows of A, whether it is a linear program), for qp_update()'s
 * checks, which read the model's dimensions from here and not from the R
 * list. */
SEXP zqp_model_dims_call(SEXP ptr) {
  zqp_model *mdl = model_of(ptr);
  SEXP out = PROTECT(Rf_allocVector(INTSXP, 3));
  INTEGER(out)[0] = mdl->p.n;
  INTEGER(out)[1] = mdl->p.m - mdl->p.n;
  INTEGER(out)[2] = mdl->lp;
  UNPROTECT(1);
  return out;
}

/* NULL, or a double vector of `length`. */
static void check_given(SEXP v, R_xlen_t length, const char *name) {
  char what[128];
  if (v == R_NilValue) return;
  if (TYPEOF(v) != REALSXP || XLENGTH(v) != length) {
    snprintf(what, sizeof(what), "%s is not a double vector of length %.0f",
             name, (double)length);
    internal(what);
  }
}

/* R's +-Inf as DAQP's +-DAQP_INF (design section 6), as zqp_pack.c does. */
static double daqp_side(double v) {
  if (v == R_PosInf) return DAQP_INF;
  if (v == R_NegInf) return -DAQP_INF;
  return v;
}

/* A side as R wrote it, for a message. */
static void side_text(char *buf, size_t size, double v) {
  if (v >= DAQP_INF)
    snprintf(buf, size, "Inf");
  else if (v <= -DAQP_INF)
    snprintf(buf, size, "-Inf");
  else
    snprintf(buf, size, "%.15g", v);
}

/* The model's sides `lo` and `up` with the given ones laid over them, for
 * the `count` constraints from `first`: R's values, mapped to DAQP's. */
static void overlay(double *to, SEXP given, int first, int count) {
  int i;
  if (given == R_NilValue) return;
  for (i = 0; i < count; i++) to[first + i] = daqp_side(REAL(given)[i]);
}

/* The checks of the sides that need the model's current ones too: a lower
 * side above its upper, an equality made an inequality or the reverse
 * (design section 7), and an infinite side on a binary bound or row, which
 * DAQP would relax (D17). `lo` and `up` hold the sides after the update. */
static void check_sides(const zqp_model *mdl, const double *lo,
                        const double *up) {
  const zqp_problem *p = &mdl->p;
  char message[400], a[40], b[40];
  int i;
  for (i = 0; i < p->m; i++) {
    const int bound = i < p->n;
    const int k = bound ? i + 1 : i - p->n + 1;
    const char *lo_name = bound ? "lower" : "bl";
    const char *up_name = bound ? "upper" : "bu";
    const int was_equality = (p->sense[i] & DAQP_IMMUTABLE) != 0;
    if ((p->sense[i] & DAQP_BINARY) && (lo[i] <= -DAQP_INF || up[i] >= DAQP_INF)) {
      snprintf(message, sizeof(message),
               "The update would give binary %s %d an infinite side: it "
               "takes `%s` or `%s`, so both must be finite.",
               bound ? "variable" : "row", k, lo_name, up_name);
      zqp_raise("zuqp_invalid_argument", message);
    }
    if (lo[i] > up[i]) {
      side_text(a, sizeof(a), lo[i]);
      side_text(b, sizeof(b), up[i]);
      snprintf(message, sizeof(message),
               "`%s` must not exceed `%s`: at %d, %s > %s.", lo_name, up_name,
               k, a, b);
      zqp_raise("zuqp_invalid_argument", message);
    }
    if ((lo[i] == up[i]) != was_equality) {
      snprintf(message, sizeof(message),
               "The update would make %s %d %s: a model's equalities (equal "
               "`%s` and `%s`) are fixed for its life, which keeps its warm "
               "start valid; rebuild it with qp_model() to change them.",
               bound ? "the bound of variable" : "row", k,
               was_equality ? "an inequality, from an equality"
                            : "an equality, from an inequality",
               lo_name, up_name);
      zqp_raise("zuqp_invalid_argument", message);
    }
  }
}

/* qp_update(): each argument NULL for unchanged, or as R checked it. */
SEXP zqp_model_update_call(SEXP ptr, SEXP s_f, SEXP s_bl, SEXP s_bu,
                           SEXP s_lower, SEXP s_upper, SEXP s_H, SEXP s_A) {
  zqp_model *mdl = model_of(ptr);
  zqp_problem *p = &mdl->p;
  const int n = p->n, m = p->m, r = m - n;
  const int sides = s_bl != R_NilValue || s_bu != R_NilValue ||
                    s_lower != R_NilValue || s_upper != R_NilValue;
  double *lo = NULL, *up = NULL, *A = NULL;
  int mask = 0, flag, i, j, k0, reform;
  double eps0;

  /* Everything is checked first, and into R_alloc() buffers: an error
   * leaves the model as it was (the unwind guard). */
  check_given(s_f, n, "f");
  check_given(s_lower, n, "lower");
  check_given(s_upper, n, "upper");
  check_given(s_bl, r, "bl");
  check_given(s_bu, r, "bu");
  if (s_H != R_NilValue) {
    /* DAQP writes through a null pointer when an LP's workspace is given
     * an H (zuqp#19): refused here too, whatever R checked. */
    if (mdl->lp)
      zqp_raise("zuqp_invalid_argument",
                "`H` cannot be updated in a model made with `H = NULL` (a "
                "linear program): rebuild it with qp_model().");
    check_given(s_H, (R_xlen_t)n * n, "H");
  }
  if (s_A != R_NilValue) {
    SEXP dim = Rf_getAttrib(s_A, R_DimSymbol);
    const int ok = r > 0 && TYPEOF(s_A) == REALSXP && TYPEOF(dim) == INTSXP &&
                   XLENGTH(dim) == 2 && INTEGER(dim)[0] == r &&
                   INTEGER(dim)[1] == n;
    if (!ok) internal("A is not a double matrix of the model's dimensions");
    /* Row-major (D3), as zqp_pack.c packs it. */
    A = (double *)R_alloc((size_t)r * n, sizeof(double));
    for (i = 0; i < r; i++)
      for (j = 0; j < n; j++)
        A[(size_t)i * n + j] = REAL(s_A)[(size_t)j * r + i];
  }
  if (sides) {
    lo = (double *)R_alloc((size_t)m, sizeof(double));
    up = (double *)R_alloc((size_t)m, sizeof(double));
    memcpy(lo, p->blower, (size_t)m * sizeof(double));
    memcpy(up, p->bupper, (size_t)m * sizeof(double));
    overlay(lo, s_lower, 0, n);
    overlay(up, s_upper, 0, n);
    overlay(lo, s_bl, n, r);
    overlay(up, s_bu, n, r);
    check_sides(mdl, lo, up);
  }

  /* From here to DAQP's flag nothing calls R: the model takes the whole
   * update, and DAQP forms it. A QP's f, H or bounds form its costs again
   * (eta's floor reads H and the bounds, zuqp#42), an LP's f too. A QP
   * whose H was scaled (zuqp#47) holds H, and f without exact
   * regularisation, times 2^f_exp: back to the caller's units first,
   * exactly, so that the update writes into them. */
  k0 = p->f_exp;
  eps0 = p->settings.eps_prox;
  reform = p->H != NULL ? s_f != R_NilValue || sides || s_H != R_NilValue
                        : s_f != R_NilValue;
  if (reform) zqp_unscale_objective(p);
  if (s_f != R_NilValue) {
    /* The caller's costs: kept apart under exact regularisation (zuqp#35),
     * else in f, to be scaled again (D23). */
    memcpy(p->reg != NULL ? p->f_user : p->f, REAL(s_f),
           (size_t)n * sizeof(double));
    mask |= DAQP_UPDATE_v;
  }
  if (sides) {
    memcpy(p->blower, lo, (size_t)m * sizeof(double));
    memcpy(p->bupper, up, (size_t)m * sizeof(double));
    mask |= DAQP_UPDATE_d;
  }
  if (s_H != R_NilValue) {
    /* R symmetrised H to the bit, so column-major is row-major. The
     * binaries with no curvature are those of the new H (zuqp#35). */
    memcpy(p->H, REAL(s_H), (size_t)n * n * sizeof(double));
    zqp_regularise_binaries(p);
    mask |= DAQP_UPDATE_Rinv;
  }
  if (A != NULL) {
    memcpy(p->A, A, (size_t)r * n * sizeof(double));
    mask |= DAQP_UPDATE_M;
  }
  /* f as DAQP is given it, from the caller's: scaled again for new costs
   * (D23), and under exact regularisation also after the binaries' sides or
   * H change, which move its linear part and constant. The exponent,
   * fval_bound and abs_subopt follow. A power of two does not move the
   * optimal working set, so the warm start stands. */
  if (reform) {
    zqp_form_costs(p);
    if (s_f != R_NilValue || p->reg != NULL) mask |= DAQP_UPDATE_v;
    /* A new exponent moves every entry of H and f (zuqp#47). eta is a
     * setting, read at each solve, so DAQP needs no update for it. */
    if (p->H != NULL && p->f_exp != k0)
      mask |= DAQP_UPDATE_Rinv | DAQP_UPDATE_v;
    /* zuqp#50: a new eps_prox is a new factor. */
    if (p->H != NULL && p->settings.eps_prox != eps0)
      mask |= DAQP_UPDATE_Rinv | DAQP_UPDATE_v;
  }
  if (mask == 0) return R_NilValue;
  flag = zqp_model_update(mdl, mask);
  /* A model set up again after a refusal, whose workspace DAQP left
   * incomplete (zuqp#38): it holds the update and is not ready, so the
   * next update or solve sets it up again. */
  if (flag == ZQP_EXIT_NO_MEMORY) zqp_alloc_error();

  /* The model holds the update whatever DAQP made of it. -1 is a status,
   * which the next solve reports; any other refusal is a setup error, as
   * in qp_solve(), and the solves report it too (D19, design section 10). */
  if (flag < 0 && flag != DAQP_EXIT_INFEASIBLE)
    setup_error("DAQP refused the update", flag,
                " The model holds the updated problem, and its solves "
                "report this status until an update DAQP accepts.");
  return R_NilValue;
}

/* qp_solve_model(). */
SEXP zqp_model_solve_call(SEXP ptr, SEXP s_raw) {
  zqp_model *mdl = model_of(ptr);
  zqp_outcome out;
  const int raw = Rf_asLogical(s_raw) == TRUE;

  /* The outcome's buffers before DAQP runs, the result after it. */
  zqp_alloc_outcome(&mdl->p, &out);
  zqp_model_solve(mdl, &out);
  /* The setup redone before the solve left the workspace incomplete
   * (zuqp#38): the model is not ready, as before. */
  if (out.setup_flag == ZQP_EXIT_NO_MEMORY) zqp_alloc_error();
  return zqp_result(&mdl->p, &out, raw);
}

/* What format() shows, or NULL for anything that is not a live model (a
 * restored or forged one), which format() prints as invalid rather than
 * raising. */
SEXP zqp_model_state_call(SEXP ptr) {
  const char *names[] = {"n",      "rows",      "lp",         "equalities",
                         "solves", "last_code", "last_status"};
  zqp_model *mdl;
  SEXP out, nms;
  int i, eq = 0;
  if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != model_tag())
    return R_NilValue;
  mdl = (zqp_model *)R_ExternalPtrAddr(ptr);
  if (mdl == NULL) return R_NilValue;
  for (i = 0; i < mdl->p.m; i++)
    if (mdl->p.sense[i] & DAQP_IMMUTABLE) eq++;
  out = PROTECT(Rf_allocVector(VECSXP, 7));
  nms = PROTECT(Rf_allocVector(STRSXP, 7));
  for (i = 0; i < 7; i++) SET_STRING_ELT(nms, i, Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nms);
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(mdl->p.n));
  SET_VECTOR_ELT(out, 1, Rf_ScalarInteger(mdl->p.m - mdl->p.n));
  SET_VECTOR_ELT(out, 2, Rf_ScalarLogical(mdl->lp));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(eq));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(mdl->solves));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(mdl->last_code));
  SET_VECTOR_ELT(out, 6, Rf_mkString(zqp_status_name(mdl->last_code)));
  UNPROTECT(2);
  return out;
}

/* c(made, freed), for the owner test. */
SEXP zqp_test_model_counts_call(void) {
  SEXP out = PROTECT(Rf_allocVector(INTSXP, 2));
  INTEGER(out)[0] = models_made;
  INTEGER(out)[1] = models_freed;
  UNPROTECT(1);
  return out;
}

/* An external pointer that is not a model's (another tag, a non-null
 * address), for the test that such a pointer is refused before it is
 * read. Its address is the counter's, which nothing reads through it. */
SEXP zqp_test_foreign_pointer_call(void) {
  return R_MakeExternalPtr(&models_made, Rf_install("not_a_model"),
                               R_NilValue);
}

/* For the tests: the settings a model's workspace reads, so that a test
 * can compare them with daqp_view() of the problem the model holds after
 * its updates (zuqp#42: eta_prox is formed again from them). */
SEXP zqp_test_model_settings_call(SEXP ptr) {
  return zqp_settings_list(&model_of(ptr)->p.settings);
}

/* For the tests: the k-th allocation of the next model fails (#12), so that
 * qp_model()'s out-of-memory refusal and the finalizer's cleanup of a model
 * half made are seen without failing the system's allocator. */
SEXP zqp_test_model_fail_alloc_call(SEXP s_k) {
  if (TYPEOF(s_k) != INTSXP || XLENGTH(s_k) != 1 ||
      INTEGER(s_k)[0] == NA_INTEGER || INTEGER(s_k)[0] < 0)
    internal("zqp_test_model_fail_alloc: k is not a count");
  zqp_model_fail_alloc(INTEGER(s_k)[0]);
  return R_NilValue;
}
