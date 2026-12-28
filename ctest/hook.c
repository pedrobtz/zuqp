/* hook.c: the counter behind hook.h (zuqp#38), for zqp-alloc-test. */
#include <stdlib.h>

#include "hook-api.h"

static long count = 0, fail_at = 0;

static int fails(void) {
  return ++count == fail_at;
}

void *zqp_hook_malloc(size_t n) {
  return fails() ? NULL : malloc(n);
}

void *zqp_hook_calloc(size_t count_, size_t size) {
  return fails() ? NULL : calloc(count_, size);
}

void zqp_hook_arm(long k) {
  count = 0;
  fail_at = k;
}

long zqp_hook_count(void) {
  return count;
}
