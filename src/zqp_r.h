/* zqp_r.h: what zuqp's files with R's headers share: packing R's vectors
 * into a zqp_problem (zqp_pack.c), building the result (zqp_result.c),
 * raising classed conditions, and the .Call entry points that zuqp.c
 * registers. */
#ifndef ZQP_R_H
#define ZQP_R_H

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#include "zqp.h"

/* Raises an R error of class c(class_, "zuqp_error", "error",
 * "condition"), with `message`, or of the root class alone when `class_`
 * is NULL; does not return. */
void zqp_raise(const char *class_, const char *message);
/* zuqp_alloc_error (zuqp#38): DAQP's setup returned without an array it
 * should have allocated (ZQP_EXIT_NO_MEMORY). Raised only once DAQP's
 * memory is freed. */
void zqp_alloc_error(void);
/* The same with the `k` classes before "zuqp_error", most specific first. */
void zqp_raise_classes(const char *const *classes, int k,
                       const char *message);

/* Settings: an R list with the 19 fields of DAQPSettings by name, and the
 * struct as such a list. */
void zqp_pack_settings(SEXP s_settings, DAQPSettings *out);
SEXP zqp_settings_list(const DAQPSettings *s);

/* A problem from the vectors R's validation produced (R/qp-solve.R), with
 * its buffers R_alloc()ed; the outcome's buffers for it. */
void zqp_pack_problem(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                      SEXP s_lower, SEXP s_upper, SEXP s_binary,
                      SEXP s_settings, zqp_problem *p);
void zqp_alloc_outcome(const zqp_problem *p, zqp_outcome *out);

/* The zuqp_result of design section 5. Snaps out->x in place, and polishes
 * it when p->polish asks (D20). With `raw`, the result carries the attribute
 * "daqp", for the tests: DAQP's unsnapped point, the sides of the working
 * set, whether equality elimination ran, n_prox, the setup's flag and
 * whether the polish was kept. */
SEXP zqp_result(const zqp_problem *p, zqp_outcome *out, int raw);
const char *zqp_status_name(int code);

/* .Call entry points. */
SEXP zqp_solve_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                    SEXP s_lower, SEXP s_upper, SEXP s_binary,
                    SEXP s_settings, SEXP s_raw);
SEXP zqp_default_settings_call(void);
SEXP zqp_settings_roundtrip_call(SEXP s_settings);
SEXP zqp_test_pack_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                        SEXP s_lower, SEXP s_upper, SEXP s_binary,
                        SEXP s_settings);
SEXP zqp_test_result_call(SEXP s_problem, SEXP s_outcome);
SEXP zqp_model_new_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_bl, SEXP s_bu,
                        SEXP s_lower, SEXP s_upper, SEXP s_binary,
                        SEXP s_settings);
SEXP zqp_model_dims_call(SEXP ptr);
SEXP zqp_model_update_call(SEXP ptr, SEXP s_f, SEXP s_bl, SEXP s_bu,
                           SEXP s_lower, SEXP s_upper, SEXP s_H, SEXP s_A);
SEXP zqp_model_solve_call(SEXP ptr, SEXP s_raw);
SEXP zqp_model_state_call(SEXP ptr);
SEXP zqp_test_model_counts_call(void);
SEXP zqp_test_foreign_pointer_call(void);
SEXP zqp_test_model_fail_alloc_call(SEXP s_k);
SEXP zqp_test_model_settings_call(SEXP ptr);
SEXP zqp_fast_values_call(SEXP s_H, SEXP s_f, SEXP s_A, SEXP s_lower,
                          SEXP s_upper, SEXP s_bl, SEXP s_bu);
SEXP zqp_test_drop_v_call(SEXP s_k);

#endif /* ZQP_R_H */
