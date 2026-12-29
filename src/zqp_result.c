/* zqp_result.c: DAQP's outcome as the zuqp_result of design section 5.
 *
 * Statuses for every exit flag of constants.h at v0.12.1, and "unknown"
 * for any other (D19); success (D18); duals and active from the final
 * working set, NA without success (D16); x snapped to the active bounds
 * (D20); regularised from the problem DAQP solved (D19); an optimum of the
 * proximal path checked, and the duals and objective of a scaled LP in the
 * caller's units (D23); and the incumbent of a branch and bound on the
 * proximal path re-solved with its binaries fixed (D18 as amended,
 * zuqp#35). */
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

/* The proximal path's check (D23): a result DAQP calls optimal, without
 * binaries, from proximal-point iterations, whose stop test is absolute. */
static int checked(int code, const zqp_problem *p, const zqp_outcome *out) {
  return code == DAQP_EXIT_OPTIMAL && !p->has_binary && out->n_prox > 0;
}

/* Snap (D20): DAQP forms x from the dual, so an active bound is missed by
 * rounding; x is set to the bound for every bound in the final working set,
 * which moves it by less than primal_tol. After branch and bound the final
 * working set is not the incumbent's (bnb.c cleans it down to the
 * equalities), so that misses the binaries: each binary bound that is
 * within primal_tol of one of its sides is set to that side (D20). */
static void snap(const zqp_problem *p, zqp_outcome *out) {
  int i;
  for (i = 0; i < p->n; i++) {
    if (!out->active[i]) continue;
    {
      const double b = out->lower[i] ? p->blower[i] : p->bupper[i];
      if (b > -DAQP_INF && b < DAQP_INF) out->x[i] = b;
    }
  }
  if (p->has_binary) {
    const double tol = p->settings.primal_tol;
    for (i = 0; i < p->n; i++) {
      if (!(p->sense[i] & DAQP_BINARY)) continue;
      if (fabs(out->x[i] - p->blower[i]) <= tol)
        out->x[i] = p->blower[i];
      else if (fabs(out->x[i] - p->bupper[i]) <= tol)
        out->x[i] = p->bupper[i];
    }
  }
}

/* What follows the snap of a solve without binaries: polish (D20), when
 * asked, on a success, and D23's check of an optimum of the proximal path,
 * whose relative stationarity goes into *kkt. Returns 1 when the check
 * fails: optimal_inexact. `leaf` is 1 for the re-solve of a branch and
 * bound's leaf, whose check is at ZQP_BNB_TOL (zuqp#40), not ZQP_KKT_TOL.
 * The work arrays are R's, freed when the .Call returns. Polish sees the
 * problem DAQP solved, a scaled LP's included, as its tolerances are in
 * that problem's units (D23). */
static int polish_and_check(const zqp_problem *p, zqp_outcome *out,
                            double *kkt, int leaf) {
  const int code = out->exitflag;
  /* zuqp#60: a proximal path zuqp chose itself (D23's Proximal, eps_prox
   * made positive) is polished, whatever the setting. */
  const int forced = p->H != NULL && p->user_eps_prox < 0 &&
                     p->settings.eps_prox > 0;
  out->polished = 0;
  if ((p->polish || forced) && zqp_success(code, 0)) {
    const double nw = zqp_polish_work_size(p, out);
    const double niw = zqp_polish_iwork_size(p, out);
    double *work = (double *)R_alloc((size_t)nw, sizeof(double));
    int *iwork = (int *)R_alloc((size_t)niw, sizeof(int));
    zqp_polish(p, out, work, iwork);
  }
  /* D23: the point and multipliers reported, polished or not, checked
   * against the KKT conditions relative to the problem's terms; past
   * ZQP_KKT_TOL (ZQP_BNB_TOL for a leaf) it is optimal_inexact, with the
   * point and no duals, and code stays DAQP's 1. */
  if (checked(code, p, out)) {
    double *g = (double *)R_alloc((size_t)p->n, sizeof(double));
    *kkt = zqp_relative_stationarity(p, out->x, out->lam, g);
    if (!zqp_kkt_passes(*kkt, leaf)) return 1;
  }
  /* zuqp#60: every success meets its bounds and rows to primal_tol, on the
   * global scale; NaN fails. */
  return zqp_success(code, 0) &&
         !(zqp_primal_violation(p, out->x) <= p->settings.primal_tol);
}

/* What the re-solve of an incumbent found, for the raw result. */
typedef struct {
  int code;   /* its exit flag */
  double gap; /* zqp_incumbent_gap(), NA when it failed */
  double kkt; /* its D23 check, NA when not checked */
  int kept;   /* 1 when its point is the one reported */
  double bound; /* zuqp#40: zqp_leaf_bound() over zqp_leaf_tol() of the
                   leaf, 1 or less when it certifies every leaf; NA when
                   not computed */
  int flips;  /* the leaves one binary away that were solved, NA when the
                 check did not run */
  int better; /* 1 when one of them beat the incumbent's leaf, NA when the
                 check did not run */
} zqp_resolve;

/* A binary bound or row with two sides: it has a leaf one flip away. */
static int flippable(const zqp_problem *p, int i) {
  return (p->sense[i] & DAQP_BINARY) && p->blower[i] != p->bupper[i];
}

/* zuqp#40, the one-flip check, after the incumbent's leaf q passed with
 * point and multipliers o. The leaf's multipliers bound every leaf
 * (zqp_leaf_bound()): when the bound is within zqp_leaf_tol(), no leaf is
 * better and nothing is solved. Otherwise the leaves one binary away whose
 * own bound allows a better one are solved (zqp_run_leaves(), into
 * outcomes allocated here, before DAQP's setup), and only after DAQP's
 * memory is freed snapped, polished when asked and checked at ZQP_BNB_TOL
 * as the leaf is. When none beats the leaf, nothing changes, and 0 is
 * returned when each of them is known to be no better: DAQP called it
 * infeasible, it passed the check and does not beat the leaf, or it passed
 * D23's own check (ZQP_KKT_TOL) and is far worse (zqp_leaf_worse()). A
 * leaf DAQP did not solve, or one that failed the check otherwise, is
 * unknown, and leaves the incumbent uncertified: 1 (zuqp#57). When one
 * beats the leaf, the tree chose the wrong binaries: the best leaf found is
 * the point reported, and 1 is returned (optimal_inexact) unless there is
 * only one binary, so that every leaf was solved, or the best leaf's own
 * multipliers bound every leaf. */
static int neighbours(const zqp_problem *p, const zqp_problem *q,
                      const zqp_outcome *o, zqp_outcome *out,
                      zqp_resolve *rs) {
  const int n = p->n, m = p->m;
  double *dec = (double *)R_alloc((size_t)m, sizeof(double));
  double bound, tol, kkt = NA_REAL, *side;
  zqp_problem r;
  zqp_outcome *outs;
  int i, j, k = 0, nb = 0, best = -1, unknown = 0, *flip;
  rs->flips = 0;
  rs->better = 0;
  bound = zqp_leaf_bound(p, q, o->lam, dec);
  tol = zqp_leaf_tol(p, o->x);
  rs->bound = tol > 0 ? bound / tol : (bound > 0 ? R_PosInf : 0);
  if (bound <= tol) return 0;
  /* A bound that is NaN certifies nothing: every flip is a candidate. */
  for (i = 0; i < m; i++) {
    if (!flippable(p, i)) continue;
    nb++;
    if (!(dec[i] <= tol)) k++;
  }
  flip = (int *)R_alloc((size_t)k, sizeof(int));
  side = (double *)R_alloc((size_t)k, sizeof(double));
  outs = (zqp_outcome *)R_alloc((size_t)k, sizeof(zqp_outcome));
  for (i = 0, j = 0; i < m; i++) {
    if (!flippable(p, i) || dec[i] <= tol) continue;
    flip[j] = i;
    side[j] = q->blower[i] == p->blower[i] ? p->bupper[i] : p->blower[i];
    zqp_alloc_outcome(q, &outs[j]);
    j++;
  }
  r.blower = (double *)R_alloc((size_t)m, sizeof(double));
  r.bupper = (double *)R_alloc((size_t)m, sizeof(double));
  r.sense = (int *)R_alloc((size_t)m, sizeof(int));
  /* Nothing allocates while DAQP owns memory: zqp_run_leaves() frees it all
   * before it returns, an incomplete workspace too (zuqp#38). */
  if (zqp_run_leaves(q, o, flip, side, k, &r, outs) == ZQP_EXIT_NO_MEMORY)
    zqp_alloc_error();
  rs->flips = k;
  memcpy(r.sense, q->sense, (size_t)m * sizeof(int));
  for (j = 0; j < k; j++) {
    zqp_outcome *on = &outs[j];
    if (!(on->exitflag > 0)) {
      /* Infeasible is no better; any other failure says nothing. */
      if (on->exitflag != DAQP_EXIT_INFEASIBLE) unknown = 1;
      continue;
    }
    zqp_flip_leaf(q, flip[j], side[j], &r);
    snap(&r, on);
    kkt = NA_REAL;
    if (polish_and_check(&r, on, &kkt, 1) || !zqp_success(on->exitflag, 0)) {
      /* Within D23's own check, the leaf's value is that close to its
       * optimum, and far worse than the incumbent's it is no better. */
      if (!(zqp_success(on->exitflag, 0) && zqp_kkt_passes(kkt, 0) &&
            zqp_leaf_worse(p, o->x, on->x)))
        unknown = 1;
      continue;
    }
    if (!zqp_leaf_beats(p, best >= 0 ? outs[best].x : o->x, on->x)) continue;
    best = j;
  }
  if (best < 0) return unknown;
  rs->better = 1;
  memcpy(out->x, outs[best].x, (size_t)n * sizeof(double));
  /* One binary: the leaf and its neighbour are every leaf. */
  if (nb == 1) return 0;
  zqp_flip_leaf(q, flip[best], side[best], &r);
  return !(zqp_leaf_bound(p, &r, outs[best].lam, dec) <=
           zqp_leaf_tol(p, outs[best].x));
}

/* D18 as amended (zuqp#35, #37): DAQP's branch and bound on the proximal
 * path branches on a problem it regularised with fixed weights, so its
 * incumbent is that problem's optimum. Its leaf, each binary bound and row
 * fixed at the incumbent's side, the caller's H and f without exact
 * regularisation, is solved again as a continuous problem in
 * a workspace of its own (zqp_run_once(), so a model's is untouched), with
 * the snap, polish and D23's check of qp_solve(). The check is at
 * ZQP_BNB_TOL, not ZQP_KKT_TOL (zuqp#40), since the leaf's gap is compared
 * at ZQP_BNB_TOL; a leaf solved off the proximal path is not checked, as in
 * qp_solve(). When the re-solve passes, its point is the one reported.
 * Returns 1 when the incumbent is not certified: the re-solve failed, or it
 * beats the incumbent by more than ZQP_BNB_TOL of the objective's terms, or
 * a leaf one binary away beats it and nothing certifies that one
 * (neighbours()).
 * Every buffer is R's, allocated before DAQP's setup; nothing allocates
 * while DAQP owns memory. */
static int resolve(const zqp_problem *p, zqp_outcome *out, zqp_resolve *rs) {
  const int n = p->n, m = p->m;
  zqp_problem q;
  zqp_outcome o;
  int pass;
  q.blower = (double *)R_alloc((size_t)m, sizeof(double));
  q.bupper = (double *)R_alloc((size_t)m, sizeof(double));
  q.sense = (int *)R_alloc((size_t)m, sizeof(int));
  q.H = p->reg != NULL ? (double *)R_alloc((size_t)n * n, sizeof(double))
                       : NULL;
  q.f = p->reg != NULL ? (double *)R_alloc((size_t)n, sizeof(double)) : NULL;
  zqp_fix_binaries(p, out->x, &q);
  zqp_alloc_outcome(&q, &o);
  zqp_run_once(&q, &o);
  /* The leaf's workspace was freed: an incomplete one is an error, as for
   * any solve (zuqp#38), not a re-solve that failed. */
  if (o.setup_flag == ZQP_EXIT_NO_MEMORY) zqp_alloc_error();
  rs->code = o.exitflag;
  if (o.exitflag > 0) snap(&q, &o);
  pass = o.exitflag > 0 && !polish_and_check(&q, &o, &rs->kkt, 1) &&
         zqp_success(o.exitflag, 0);
  if (!pass) return 1;
  rs->gap = zqp_incumbent_gap(p, out->x, o.x);
  memcpy(out->x, o.x, (size_t)n * sizeof(double));
  rs->kept = 1;
  if (!(rs->gap <= ZQP_BNB_TOL)) return 1;
  /* zuqp#40: the leaf is right; whether it is the right leaf. */
  return neighbours(p, &q, &o, out, rs);
}

static const char *field_names[] = {
    "x",          "value",      "status", "success",    "duals",
    "active",     "regularised", "iterations", "nodes", "solve_time",
    "setup_time", "code"};
#define ZQP_N_RESULT 12
#define ZQP_N_RAW 15

SEXP zqp_result(const zqp_problem *p, zqp_outcome *out, int raw) {
  const int n = p->n, m = p->m;
  const int has_binary = p->has_binary;
  int code = out->exitflag;
  /* A point exists for a positive flag; for a negative one DAQP's x is
   * its last iterate, not a solution (design section 5). */
  int has_x = code > 0;
  /* zuqp#63: an indefinite H on the proximal path, which DAQP solves, is
   * the setup error DAQP raises for one with eps_prox = 0. */
  if (p->H != NULL && out->n_prox > 0) {
    double *w = (double *)R_alloc((size_t)n * n, sizeof(double));
    if (!zqp_psd(p->H, n, w))
      zqp_raise("zuqp_setup_error",
                "H is not positive semidefinite (nonconvex), to 1e-10 of "
                "its largest entry.");
  }
  /* What DAQP's flag says; the checks below can take it back (D23, D18 as
   * amended). */
  const int daqp_success = zqp_success(code, has_binary);
  int success, has_duals, inexact = 0, resolved = 0, flagged = 0;
  double kkt = NA_REAL;
  zqp_resolve rs = {NA_INTEGER, NA_REAL, NA_REAL, 0,
                    NA_REAL,    NA_INTEGER, NA_LOGICAL};
  SEXP res, names, x, duals, active, daqp = R_NilValue;
  int i, nprotect = 0;

  /* What DAQP itself left, before the snap, for the tests: its point, the
   * side of each constraint in the working set, and how it solved; then
   * D23's exponent and check, and the re-solve's outcome. */
  if (raw) {
    const char *daqp_names[] = {"x",          "lower",       "reduced",
                                "n_prox",     "setup_flag",  "polished",
                                "f_exp",      "kkt",         "resolve_code",
                                "resolve_gap", "resolve_kkt", "resolve_kept",
                                "resolve_bound", "resolve_flips",
                                "resolve_better"};
    SEXP v, dn;
    daqp = PROTECT(Rf_allocVector(VECSXP, ZQP_N_RAW));
    nprotect++;
    dn = PROTECT(Rf_allocVector(STRSXP, ZQP_N_RAW));
    nprotect++;
    for (i = 0; i < ZQP_N_RAW; i++)
      SET_STRING_ELT(dn, i, Rf_mkChar(daqp_names[i]));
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

  if (has_x) snap(p, out);

  out->polished = 0;
  if (!has_binary) {
    /* Polish and the check on a solution whose working set is its own: no
     * branch and bound, which leaves the last node's. */
    if (has_x) inexact = polish_and_check(p, out, &kkt, 0);
  } else if (has_x && out->n_prox > 0 &&
             (code == DAQP_EXIT_OPTIMAL || code == DAQP_EXIT_OPTIMAL_INEXACT)) {
    /* An incumbent of the proximal path, re-solved (D18 as amended). */
    resolved = 1;
    flagged = resolve(p, out, &rs);
  }
  success = daqp_success && !inexact && !flagged;
  /* zuqp#59: fval_bound bounds the caller's objective at the point
   * reported, the limit itself accepted; past it there is no point to
   * report, as DAQP would have pruned it. */
  if (has_x && p->user_fval_bound < DAQP_INF &&
      zqp_objective(p, out->x) > p->user_fval_bound) {
    code = DAQP_EXIT_INFEASIBLE;
    has_x = 0;
    success = inexact = flagged = 0;
  }
  /* DAQP leaves the previous lam in place on failure, and bnb.c the last
   * node's, so neither is reported then (D16). */
  has_duals = success && !has_binary;

  /* The multipliers of a scaled LP, in the caller's units (D23). */
  if (p->f_exp > 0)
    for (i = 0; i < m; i++) out->lam[i] = ldexp(out->lam[i], -p->f_exp);

  if (raw) {
    SET_VECTOR_ELT(daqp, 5, Rf_ScalarLogical(out->polished));
    SET_VECTOR_ELT(daqp, 6, Rf_ScalarInteger(p->f_exp));
    SET_VECTOR_ELT(daqp, 7, Rf_ScalarReal(kkt));
    SET_VECTOR_ELT(daqp, 8, Rf_ScalarInteger(resolved ? rs.code : NA_INTEGER));
    SET_VECTOR_ELT(daqp, 9, Rf_ScalarReal(rs.gap));
    SET_VECTOR_ELT(daqp, 10, Rf_ScalarReal(rs.kkt));
    SET_VECTOR_ELT(daqp, 11, Rf_ScalarLogical(rs.kept));
    SET_VECTOR_ELT(daqp, 12, Rf_ScalarReal(rs.bound));
    SET_VECTOR_ELT(daqp, 13, Rf_ScalarInteger(rs.flips));
    SET_VECTOR_ELT(daqp, 14, Rf_ScalarLogical(rs.better));
  }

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
                 Rf_ScalarReal(has_x ? zqp_objective(p, out->x) : NA_REAL));
  SET_VECTOR_ELT(res, 2, Rf_mkString(inexact || flagged
                                         ? "optimal_inexact"
                                         : zqp_status_name(code)));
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
