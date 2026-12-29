/* zqp_model_run.c: a model's calls into DAQP, setup, update, solve and
 * free, with no R in this file (design sections 7, 9 and 12).
 *
 * A model needs daqp_update_ldp(), which utils.h declares, and utils.h
 * includes <windows.h> under PROFILING on Windows, which R's headers do not
 * expect; so it is defined here, in a file without R's headers, and
 * zqp_model.c, which has them, calls these functions instead (design
 * section 9). Nothing here can raise an R error, so no call into DAQP is
 * ever left half done by a longjmp: R sees the workspace only between these
 * calls, when it is consistent. */
#define ZQP_DAQP_UTILS
#include <stdlib.h>
#include <string.h>

#include "zqp.h"

#if defined(R_R_H) || defined(R_INTERNALS_H_)
#error "zqp_model_run.c must not include R's headers: it calls DAQP"
#endif

/* The test hook (zqp_test_model_fail_alloc, test-model-state.R and
 * ctest/zqp-test.c): zqp_model_fail_alloc(k) makes the k-th allocation of
 * the next model fail, counted from 1 at zqp_model_alloc(); 0 fails none.
 * Only the next model is armed. Nothing else calls it, so a model's
 * allocation fails only when the system's does. */
static int fail_next = 0, fail_this = 0, allocations = 0;

void zqp_model_fail_alloc(int k) {
  fail_next = k;
}

static int fails(void) {
  return fail_this > 0 && ++allocations == fail_this;
}

zqp_model *zqp_model_alloc(void) {
  fail_this = fail_next;
  fail_next = 0;
  allocations = 0;
  if (fails()) return NULL;
  return (zqp_model *)calloc(1, sizeof(zqp_model));
}

/* A copy of `count` elements of `size` bytes, or NULL; `*ok` is cleared
 * when an allocation fails. */
static void *copy_of(const void *from, size_t count, size_t size, int *ok) {
  void *to;
  if (from == NULL || count == 0) return NULL;
  to = fails() ? NULL : malloc(count * size);
  if (to == NULL) {
    *ok = 0;
    return NULL;
  }
  memcpy(to, from, count * size);
  return to;
}

int zqp_model_init(zqp_model *mdl, const zqp_problem *src) {
  zqp_problem *p = &mdl->p;
  const size_t n = (size_t)src->n, m = (size_t)src->m;
  int ok = 1;
  p->n = src->n;
  p->m = src->m;
  p->ms = src->ms;
  p->settings = src->settings;
  p->has_binary = src->has_binary;
  p->polish = src->polish;
  /* f arrives scaled (D23), and the caller's bound and tolerance with it,
   * so that an update of f can scale the new costs afresh. */
  p->f_exp = src->f_exp;
  p->user_fval_bound = src->user_fval_bound;
  p->user_abs_subopt = src->user_abs_subopt;
  /* zuqp#42: the caller's eta_prox, from which updates form it again. */
  p->user_eta_prox = src->user_eta_prox;
  p->user_eps_prox = src->user_eps_prox;
  /* Exact regularisation (zuqp#35): reg and the caller's costs, so that an
   * update of f, of the binaries' sides or of H forms f afresh. */
  p->reg_const = src->reg_const;
  mdl->lp = src->H == NULL;
  /* Each pointer is stored as soon as it exists, so zqp_model_free() frees
   * whatever was allocated before one failed. */
  p->H = (double *)copy_of(src->H, n * n, sizeof(double), &ok);
  p->f = (double *)copy_of(src->f, n, sizeof(double), &ok);
  p->A = (double *)copy_of(src->A, (m - n) * n, sizeof(double), &ok);
  p->blower = (double *)copy_of(src->blower, m, sizeof(double), &ok);
  p->bupper = (double *)copy_of(src->bupper, m, sizeof(double), &ok);
  p->sense = (int *)copy_of(src->sense, m, sizeof(int), &ok);
  p->reg = (double *)copy_of(src->reg, n, sizeof(double), &ok);
  p->f_user = (double *)copy_of(src->f_user, n, sizeof(double), &ok);
  return ok;
}

int zqp_model_setup(zqp_model *mdl, double *setup_time) {
  zqp_problem *p = &mdl->p;
  DAQPProblem *qp = &mdl->qp;
  int flag;

  /* Zeroed before setup (design section 12): also after a setup DAQP
   * refused, which freed what it had allocated but left its pointers. */
  memset(qp, 0, sizeof(*qp));
  memset(&mdl->work, 0, sizeof(mdl->work));
  qp->n = p->n;
  qp->m = p->m;
  qp->ms = p->ms;
  qp->H = p->H;
  qp->f = p->f;
  qp->A = p->A;
  qp->bupper = p->bupper;
  qp->blower = p->blower;
  /* The sense zuqp packed (equalities ACTIVE + IMMUTABLE); DAQP copies it
   * into work.sense and never writes to it. */
  qp->sense = p->sense;
  qp->break_points = NULL;
  qp->nh = 0;
  qp->problem_type = 0;

  /* zuqp owns the settings (design section 12). */
  mdl->work.settings = &p->settings;

  /* No DAQP_UPDATE_unconstrained, whose check resets the working set when
   * the unconstrained optimum is feasible, and no DAQP_UPDATE_eliminate:
   * a model starts warm, and is equality-reduced only when eq_reduction
   * is 1 (design section 7). */
  flag = setup_daqp_main(qp, &mdl->work, setup_time, 0);
  if (flag < 0) {
    /* setup_daqp_main() freed the workspace and the LDP, and did not free
     * the settings, which it did not allocate. */
    memset(&mdl->work, 0, sizeof(mdl->work));
    mdl->ready = 0;
    return flag;
  }
  if (!zqp_daqp_allocated(&mdl->work, qp)) {
    /* An array setup should have made is missing (zuqp#38): freed as
     * zqp_run_once() frees it, and the model is not ready, so the next
     * update or solve sets it up again. */
    mdl->work.settings = NULL;
    free_daqp_workspace(&mdl->work);
    free_daqp_ldp(&mdl->work);
    memset(&mdl->work, 0, sizeof(mdl->work));
    mdl->ready = 0;
    return ZQP_EXIT_NO_MEMORY;
  }
  /* D12: from now on the problem's sense is the workspace's, so an update
   * of H or A, which needs DAQP_UPDATE_sense, keeps the working set. */
  qp->sense = mdl->work.sense;
  mdl->ready = 1;
  return flag;
}

int zqp_model_update(zqp_model *mdl, int mask) {
  /* A model DAQP refused at setup has no workspace to update: the setup
   * is redone with the problem as it now is. */
  if (!mdl->ready) return zqp_model_setup(mdl, NULL);
  /* DAQP needs DAQP_UPDATE_sense with H or A, and keeps the working set
   * because qp.sense is work.sense (design section 7, D12). */
  if (mask & (DAQP_UPDATE_Rinv | DAQP_UPDATE_M)) mask |= DAQP_UPDATE_sense;
  /* A refused update stays pending in DAQP, which forms it again before
   * the next solve and reports its flag if it fails again (D19). */
  return daqp_update_ldp(mask, &mdl->work, &mdl->qp);
}

void zqp_model_solve(zqp_model *mdl, zqp_outcome *out) {
  DAQPResult res;
  double setup_time = 0;

  memset(&res, 0, sizeof(res));
  res.x = out->x;
  res.lam = out->lam;
  out->setup_flag = 1;
  out->setup_time = 0;

  if (!mdl->ready) {
    /* As DAQP redoes a refused update before a solve, a refused setup is
     * redone, and its flag is the solve's status. */
    const int flag = zqp_model_setup(mdl, &setup_time);
    out->setup_flag = flag;
    out->setup_time = setup_time;
    if (flag < 0) {
      out->exitflag = flag;
      out->iterations = 0;
      out->nodes = 0;
      out->n_prox = 0;
      out->reduced = 0;
      out->solve_time = 0;
      /* An incomplete workspace (zuqp#38) is an error, not a solve. */
      if (flag != ZQP_EXIT_NO_MEMORY) {
        mdl->solves++;
        mdl->last_code = flag;
      }
      return;
    }
  }

  zqp_daqp_solve(&res, &mdl->work, zqp_fval_offset(&mdl->p));
  zqp_read_outcome(&mdl->work, &res, mdl->p.m, out);
  mdl->solves++;
  mdl->last_code = out->exitflag;
}

void zqp_model_free(zqp_model *mdl) {
  zqp_problem *p;
  if (mdl == NULL) return;
  if (mdl->ready) {
    /* Design section 12: zuqp's settings are not DAQP's to free, then
     * the workspace before the LDP. */
    mdl->work.settings = NULL;
    free_daqp_workspace(&mdl->work);
    free_daqp_ldp(&mdl->work);
    mdl->ready = 0;
  }
  p = &mdl->p;
  free(p->H);
  free(p->f);
  free(p->A);
  free(p->blower);
  free(p->bupper);
  free(p->sense);
  free(p->reg);
  free(p->f_user);
  free(mdl);
}
