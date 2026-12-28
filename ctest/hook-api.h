/* hook-api.h: the allocation counter of zqp-alloc-test (zuqp#38), for
 * DAQP's objects built with -include hook.h, in ctest/ only. Every
 * malloc() and calloc() DAQP makes is counted from 1; the k-th fails when
 * the counter is armed with k (0: none). Plain C, no R. */
#ifndef ZQP_HOOK_API_H
#define ZQP_HOOK_API_H

#include <stddef.h>

void *zqp_hook_malloc(size_t n);
void *zqp_hook_calloc(size_t count, size_t size);
/* Counts from 0 again, and fails the k-th allocation (0: none). */
void zqp_hook_arm(long k);
/* The allocations counted since the last zqp_hook_arm(). */
long zqp_hook_count(void);

#endif /* ZQP_HOOK_API_H */
