#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <R_ext/Visibility.h>

/* The .Call routines. Each stage that adds one lists it here; until then
 * the table holds only its terminator. */
static const R_CallMethodDef call_methods[] = {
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
