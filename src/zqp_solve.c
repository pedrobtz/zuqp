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
  zqp_alloc_outcome(&p, &out);

  zqp_run_once(&p, &out);

  /* A setup DAQP refuses is an error, except INFEASIBLE, which is a status
   * (design sections 5 and 10, D19). */
  if (out.setup_flag < 0 && out.setup_flag != DAQP_EXIT_INFEASIBLE) {
    snprintf(message, sizeof(message),
             "DAQP's setup refused the problem: %s (DAQP exit flag %d).",
             zqp_status_name(out.setup_flag), out.setup_flag);
    zqp_raise("zuqp_setup_error", message);
  }
  return zqp_result(&p, &out, Rf_asLogical(s_raw) == TRUE);
}
