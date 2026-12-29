/* zqp_solve.c: qp_solve()'s .Call entry point (design sections 4 and 12).
 *
 * Every buffer is R_alloc()ed while packing, before DAQP allocates
 * anything; zqp_run_once() then owns DAQP's memory from setup to free and
 * calls no R; only after it returns is the R result allocated. An R error
 * at any point therefore leaves no DAQP memory behind. */
#include <stdio.h>

#include "zqp_r.h"

SEXP zqp_solve_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                    SEXP s_lower, SEXP s_upper, SEXP s_binary,
                    SEXP s_settings, SEXP s_raw) {
  zqp_problem p;
  zqp_outcome out;
  char message[200];

  zqp_pack_problem(s_H, s_f, s_A, s_bl, s_bu, s_lower, s_upper, s_binary,
                   s_settings, &p);
  /* zuqp#68: a one-shot solve's regularisation keeps each binary's cost. */
  zqp_cap_regularisation(&p);
  zqp_alloc_outcome(&p, &out);

  zqp_run_once(&p, &out);

  /* A workspace DAQP's setup left incomplete (zuqp#38), then a setup DAQP
   * refuses, are errors, except INFEASIBLE, which is a status (design
   * sections 5 and 10, D19). */
  if (out.setup_flag == ZQP_EXIT_NO_MEMORY) zqp_alloc_error();
  if (out.setup_flag < 0 && out.setup_flag != DAQP_EXIT_INFEASIBLE) {
    snprintf(message, sizeof(message),
             "DAQP's setup refused the problem: %s (DAQP exit flag %d).",
             zqp_status_name(out.setup_flag), out.setup_flag);
    zqp_raise("zuqp_setup_error", message);
  }
  return zqp_result(&p, &out, Rf_asLogical(s_raw) == TRUE);
}

/* For the tests (zuqp#38): the k-th DAQP setup from now, one-shot, a
 * re-solve's or a model's, loses work->v as a failed allocation leaves it
 * (zqp_daqp_drop_v()); 0 disarms it. */
SEXP zqp_test_drop_v_call(SEXP s_k) {
  if (TYPEOF(s_k) != INTSXP || XLENGTH(s_k) != 1 ||
      INTEGER(s_k)[0] == NA_INTEGER || INTEGER(s_k)[0] < 0)
    zqp_raise("zuqp_internal_error", "zqp_test_drop_v: k is not a count");
  zqp_daqp_drop_v(INTEGER(s_k)[0]);
  return R_NilValue;
}
