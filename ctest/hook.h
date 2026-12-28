/* hook.h: included first in each of DAQP's files for zqp-alloc-test only
 * (-include hook.h, ctest/Makefile), never in the package build: DAQP's
 * malloc() and calloc() go through hook.c's counter. */
#ifndef ZQP_HOOK_H
#define ZQP_HOOK_H

#include <stdlib.h>

#include "hook-api.h"

#define malloc(n) zqp_hook_malloc(n)
#define calloc(count, size) zqp_hook_calloc(count, size)

#endif /* ZQP_HOOK_H */
