/* zqp_result.c: DAQP's outcome as the zuqp_result of design section 5.
 *
 * Statuses for every exit flag of constants.h at v0.12.1, and "unknown"
 * for any other (D19); success (D18); duals and active from the final
 * working set, NA without success (D16); x snapped to the active bounds
 * (D20); regularised from the problem DAQP solved (D19). */
#include <math.h>
#include <string.h>

#include "zqp_r.h"

/* One status per exit flag (design section 5). The DAQP_EXIT_ macros, not
 * their values, so that a re-vendor which renames one fails to build. */
const char *zqp_status_name(int code) {
  switch (code) {
  case DAQP_EXIT_FEASIBLE:
    return "feasible";
  case DAQP_EXIT_OPTIMAL_INEXACT:
    return "optimal_inexact";
  case DAQP_EXIT_CONSTRAINED_POINT:
    return "constrained_point";
  case DAQP_EXIT_SOFT_OPTIMAL:
    return "soft_optimal";
  case DAQP_EXIT_OPTIMAL:
    return "optimal";
  case DAQP_EXIT_INFEASIBLE:
    return "infeasible";
  case DAQP_EXIT_CYCLE:
    return "cycling";
  case DAQP_EXIT_UNBOUNDED:
    return "unbounded";
  case DAQP_EXIT_ITERLIMIT:
    return "iteration_limit";
  case DAQP_EXIT_NONCONVEX:
    return "nonconvex";
  case DAQP_EXIT_OVERDETERMINED_INITIAL:
    return "overdetermined_initial";
  case DAQP_EXIT_TIMELIMIT:
    return "time_limit";
  case DAQP_EXIT_UNSUPPORTED:
    return "unsupported";
  default:
    /* A flag a re-vendor added: the package degrades rather than breaks. */
    return "unknown";
  }
}

/* D18: optimal and soft_optimal; optimal_inexact only with binary
 * constraints; nothing else, constrained_point and unknown flags
 * included. */
static int zqp_success(int code, int has_binary) {
  return code == DAQP_EXIT_OPTIMAL || code == DAQP_EXIT_SOFT_OPTIMAL ||
         (code == DAQP_EXIT_OPTIMAL_INEXACT && has_binary);
}

/* 1/2 x'Hx + f'x, at the point the result reports. */
static double objective(const zqp_problem *p, const double *x) {
  const int n = p->n;
  double quad = 0, lin = 0;
  int i, j;
  for (i = 0; i < n; i++) lin += p->f[i] * x[i];
  if (p->H != NULL) {
    for (j = 0; j < n; j++) {
      const double *Hj = p->H + (size_t)j * n;
      double s = 0;
      for (i = 0; i < n; i++) s += Hj[i] * x[i];
      quad += x[j] * s;
    }
  }
  return 0.5 * quad + lin;
}

static const char *field_names[] = {
    "x",          "value",      "status", "success",    "duals",
    "active",     "regularised", "iterations", "nodes", "solve_time",
    "setup_time", "code"};
#define ZQP_N_RESULT 12

SEXP zqp_result(const zqp_problem *p, zqp_outcome *out, int raw) {
  const int n = p->n, m = p->m, code = out->exitflag;
  const int has_binary = p->has_binary;
  /* A point exists for a positive flag; for a negative one DAQP's x is
   * its last iterate, not a solution (design section 5). */
  const int has_x = code > 0;
  const int success = zqp_success(code, has_binary);
  /* DAQP leaves the previous lam in place on failure, and bnb.c the last
   * node's, so neither is reported then (D16). */
  const int has_duals = success && !has_binary;
  SEXP res, names, x, duals, active, daqp = R_NilValue;
  int i, nprotect = 0;

  /* What DAQP itself left, before the snap, for the tests: its point, the
   * side of each constraint in the working set, and how it solved. */
  if (raw) {
    const char *daqp_names[] = {"x",          "lower",   "reduced",
                                "n_prox",     "setup_flag", "polished"};
    SEXP v, dn;
    daqp = PROTECT(Rf_allocVector(VECSXP, 6));
    nprotect++;
    dn = PROTECT(Rf_allocVector(STRSXP, 6));
    nprotect++;
    for (i = 0; i < 6; i++) SET_STRING_ELT(dn, i, Rf_mkChar(daqp_names[i]));
    Rf_setAttrib(daqp, R_NamesSymbol, dn);
    v = Rf_allocVector(REALSXP, n);
    SET_VECTOR_ELT(daqp, 0, v);
    memcpy(REAL(v), out->x, (size_t)n * sizeof(double));
    v = Rf_allocVector(LGLSXP, m);
    SET_VECTOR_ELT(daqp, 1, v);
    for (i = 0; i < m; i++) LOGICAL(v)[i] = out->lower[i] != 0;
    SET_VECTOR_ELT(daqp, 2, Rf_ScalarLogical(out->reduced != 0));
    SET_VECTOR_ELT(daqp, 3, Rf_ScalarInteger(out->n_prox));
    SET_VECTOR_ELT(daqp, 4, Rf_ScalarInteger(out->setup_flag));
  }

  /* Snap (D20): DAQP forms x from the dual, so an active bound is missed
   * by rounding; x is set to the bound for every bound in the final
   * working set, which moves it by less than primal_tol. */
  if (has_x) {
    for (i = 0; i < n; i++) {
      if (!out->active[i]) continue;
      {
        const double b = out->lower[i] ? p->blower[i] : p->bupper[i];
        if (b > -DAQP_INF && b < DAQP_INF) out->x[i] = b;
      }
    }
  }

  /* After branch and bound the final working set is not the incumbent's
   * (bnb.c cleans it down to the equalities), so the snap above misses the
   * binaries. Each binary bound that is within primal_tol of one of its
   * sides is set to that side (D20). */
  if (has_x && has_binary) {
    const double tol = p->settings.primal_tol;
    for (i = 0; i < n; i++) {
      if (!(p->sense[i] & DAQP_BINARY)) continue;
      if (fabs(out->x[i] - p->blower[i]) <= tol)
        out->x[i] = p->blower[i];
      else if (fabs(out->x[i] - p->bupper[i]) <= tol)
        out->x[i] = p->bupper[i];
    }
  }

  /* Polish (D20), when asked, on a solution whose working set is its own:
   * a success, and no branch and bound, which leaves the last node's. The
   * work arrays are R's, freed when the .Call returns. */
  out->polished = 0;
  if (p->polish && success && !has_binary) {
    const double nw = zqp_polish_work_size(p, out);
    const double niw = zqp_polish_iwork_size(p, out);
    double *work = (double *)R_alloc((size_t)nw, sizeof(double));
    int *iwork = (int *)R_alloc((size_t)niw, sizeof(int));
    zqp_polish(p, out, work, iwork);
  }
  if (raw) SET_VECTOR_ELT(daqp, 5, Rf_ScalarLogical(out->polished));

  res = PROTECT(Rf_allocVector(VECSXP, ZQP_N_RESULT));
  nprotect++;
  names = PROTECT(Rf_allocVector(STRSXP, ZQP_N_RESULT));
  nprotect++;
  for (i = 0; i < ZQP_N_RESULT; i++)
    SET_STRING_ELT(names, i, Rf_mkChar(field_names[i]));
  Rf_setAttrib(res, R_NamesSymbol, names);

  x = Rf_allocVector(REALSXP, n);
  SET_VECTOR_ELT(res, 0, x);
  for (i = 0; i < n; i++) REAL(x)[i] = has_x ? out->x[i] : NA_REAL;

  SET_VECTOR_ELT(res, 1,
                 Rf_ScalarReal(has_x ? objective(p, out->x) : NA_REAL));
  SET_VECTOR_ELT(res, 2, Rf_mkString(zqp_status_name(code)));
  SET_VECTOR_ELT(res, 3, Rf_ScalarLogical(success));

  duals = Rf_allocVector(REALSXP, m);
  SET_VECTOR_ELT(res, 4, duals);
  active = Rf_allocVector(LGLSXP, m);
  SET_VECTOR_ELT(res, 5, active);
  for (i = 0; i < m; i++) {
    REAL(duals)[i] = has_duals ? out->lam[i] : NA_REAL;
    LOGICAL(active)[i] = has_duals ? (out->active[i] != 0) : NA_LOGICAL;
  }

  SET_VECTOR_ELT(res, 6, Rf_ScalarLogical(out->n_prox > 0));
  SET_VECTOR_ELT(res, 7, Rf_ScalarInteger(out->iterations));
  SET_VECTOR_ELT(res, 8, Rf_ScalarInteger(out->nodes));
  SET_VECTOR_ELT(res, 9, Rf_ScalarReal(out->solve_time));
  SET_VECTOR_ELT(res, 10, Rf_ScalarReal(out->setup_time));
  SET_VECTOR_ELT(res, 11, Rf_ScalarInteger(code));

  Rf_setAttrib(res, R_ClassSymbol, Rf_mkString("zuqp_result"));
  if (raw) Rf_setAttrib(res, Rf_install("daqp"), daqp);

  UNPROTECT(nprotect);
  return res;
}

/* A result from a made-up outcome, for test-status.R, test-duals.R and
 * test-semidefinite.R: every flag, the unknown fallback, the snap and the
 * polish, through the same code as a solve. `s_problem` is the list of
 * zqp_pack_problem()'s arguments, binary and the settings included;
 * `s_outcome` is list(code, x, lam, active, lower, n_prox). */
SEXP zqp_test_result_call(SEXP s_problem, SEXP s_outcome) {
  zqp_problem p;
  zqp_outcome out;
  SEXP v;
  int i;
  if (TYPEOF(s_problem) != VECSXP || XLENGTH(s_problem) != 9 ||
      TYPEOF(s_outcome) != VECSXP || XLENGTH(s_outcome) != 6)
    zqp_raise("zuqp_internal_error", "zqp_test_result: malformed arguments");
  zqp_pack_problem(VECTOR_ELT(s_problem, 0), VECTOR_ELT(s_problem, 1),
                   VECTOR_ELT(s_problem, 2), VECTOR_ELT(s_problem, 3),
                   VECTOR_ELT(s_problem, 4), VECTOR_ELT(s_problem, 5),
                   VECTOR_ELT(s_problem, 6), VECTOR_ELT(s_problem, 7),
                   VECTOR_ELT(s_problem, 8), &p);
  zqp_alloc_outcome(&p, &out);
  out.exitflag = Rf_asInteger(VECTOR_ELT(s_outcome, 0));
  out.setup_flag = 1;
  v = VECTOR_ELT(s_outcome, 1);
  if (TYPEOF(v) != REALSXP || XLENGTH(v) != p.n)
    zqp_raise("zuqp_internal_error", "zqp_test_result: x");
  for (i = 0; i < p.n; i++) out.x[i] = REAL(v)[i];
  v = VECTOR_ELT(s_outcome, 2);
  if (TYPEOF(v) != REALSXP || XLENGTH(v) != p.m)
    zqp_raise("zuqp_internal_error", "zqp_test_result: lam");
  for (i = 0; i < p.m; i++) out.lam[i] = REAL(v)[i];
  v = VECTOR_ELT(s_outcome, 3);
  if (TYPEOF(v) != LGLSXP || XLENGTH(v) != p.m)
    zqp_raise("zuqp_internal_error", "zqp_test_result: active");
  for (i = 0; i < p.m; i++) out.active[i] = LOGICAL(v)[i] == TRUE;
  v = VECTOR_ELT(s_outcome, 4);
  if (TYPEOF(v) != LGLSXP || XLENGTH(v) != p.m)
    zqp_raise("zuqp_internal_error", "zqp_test_result: lower");
  for (i = 0; i < p.m; i++) out.lower[i] = LOGICAL(v)[i] == TRUE;
  out.n_prox = Rf_asInteger(VECTOR_ELT(s_outcome, 5));
  return zqp_result(&p, &out, 1);
}
