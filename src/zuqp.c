#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

#include "zqp_r.h"

/* The .Call routines: each stage that adds one lists it here. The
 * zqp_test_ ones exist for the tests, which reach them through
 * zuqp:::zqp_test_*(); they solve nothing. */
static const R_CallMethodDef call_methods[] = {
  {"zqp_solve", (DL_FUNC)&zqp_solve_call, 9},
  {"zqp_default_settings", (DL_FUNC)&zqp_default_settings_call, 0},
  {"zqp_settings_roundtrip", (DL_FUNC)&zqp_settings_roundtrip_call, 1},
  {"zqp_test_pack", (DL_FUNC)&zqp_test_pack_call, 8},
  {"zqp_test_result", (DL_FUNC)&zqp_test_result_call, 2},
  {NULL, NULL, 0}
};

/* The only exported symbol (design section 3, R3): everything else is
 * hidden by $(C_VISIBILITY) in src/Makevars, and routines are reached
 * through this table only, never by a name looked up at run time. */
void attribute_visible R_init_zuqp(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
