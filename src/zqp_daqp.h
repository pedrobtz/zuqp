/* zqp_daqp.h: the one file that includes DAQP's headers (design section 9),
 * so that a re-vendor which renames a DAQP function or moves a declaration
 * touches this file only. zuqp's C includes this, never api.h or utils.h
 * directly, and ctest/ builds DAQP through it.
 *
 * api.h always: the problem, settings, workspace and result types, setup,
 * solve and free (DAQP's public interface).
 *
 * utils.h only where ZQP_DAQP_UTILS is defined before this include: it
 * declares daqp_update_ldp(), which models need (design section 7) and DAQP's
 * own Python and Julia interfaces call too, but under PROFILING on Windows it
 * also includes <windows.h>, whose macros R's headers do not expect. So a
 * file that includes R's headers does not define ZQP_DAQP_UTILS, and the
 * #error below holds that for the order in which it can be seen. */
#ifndef ZQP_DAQP_H
#define ZQP_DAQP_H

#include "api.h"

#ifdef ZQP_DAQP_UTILS
#if defined(R_R_H) || defined(R_INTERNALS_H_)
#error "zqp_daqp.h: ZQP_DAQP_UTILS (utils.h, <windows.h>) in a file that includes R's headers"
#endif
#include "utils.h"
#endif

#endif /* ZQP_DAQP_H */
