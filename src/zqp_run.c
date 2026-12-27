/* zqp_run.c: one solve from setup to free, with no R in between.
 *
 * Every byte DAQP allocates is allocated and freed in zqp_run_once(). The
 * file includes none of R's headers, so nothing here can raise an R error
 * or be interrupted by one while DAQP owns memory (design section 12): R
 * allocates the result only after this returns. */
#include <string.h>

#include "zqp.h"

#if defined(R_R_H) || defined(R_INTERNALS_H_)
#error "zqp_run.c must not include R's headers: it runs while DAQP owns memory"
#endif

void zqp_read_outcome(const DAQPWorkspace *work, const DAQPResult *res, int m,
                      zqp_outcome *out) {
  int i;
  out->exitflag = res->exitflag;
  out->iterations = res->iter;
  out->nodes = res->nodes;
  out->solve_time = res->solve_time;

  /* The final working set, of the original problem: daqp_eq_expand()
   * carries the reduced problem's working set over to the constraints it
   * kept, and an eliminated equality stays ACTIVE + IMMUTABLE (D16). A
   * general row DAQP found to be zero keeps its state in other bits,
   * which DAQP_ZERO_ROW_SENSE() reads. */
  for (i = 0; i < m; i++) {
    const int s = DAQP_ZERO_ROW_SENSE(work->sense[i]);
    out->active[i] = (s & DAQP_ACTIVE) != 0;
    out->lower[i] = (s & DAQP_LOWER) != 0;
  }

  /* Whether proximal-point iterations ran, of the problem DAQP solved
   * (D19): after daqp_solve() the workspace describes the original
   * problem again, and the eliminated one, which was solved, is in
   * work->eq->other. */
  out->reduced = DAQP_IS_REDUCED(work);
  out->n_prox = out->reduced ? work->eq->other.n_prox : work->n_prox;
}

void zqp_run_once(zqp_problem *p, zqp_outcome *out) {
  DAQPProblem qp;
  DAQPWorkspace work;
  DAQPResult res;
  int flag;

  /* Zeroed before setup (design section 12, D19): setup_daqp_main() sets
   * most fields, but not all, and what it does not set must not be stack
   * garbage. */
  memset(&qp, 0, sizeof(qp));
  memset(&work, 0, sizeof(work));
  memset(&res, 0, sizeof(res));

  qp.n = p->n;
  qp.m = p->m;
  qp.ms = p->ms;
  qp.H = p->H;
  qp.f = p->f;
  qp.A = p->A;
  qp.bupper = p->bupper;
  qp.blower = p->blower;
  qp.sense = p->sense;
  qp.break_points = NULL;
  qp.nh = 0;
  qp.problem_type = 0;

  res.x = out->x;
  res.lam = out->lam;

  /* zuqp owns the settings, so DAQP must not free them (design section
   * 12): work.settings is set to NULL before free_daqp_workspace(), as
   * daqp_quadprog() does. */
  work.settings = &p->settings;

  /* As daqp_quadprog(): the problem is solved once, so DAQP may take the
   * unconstrained optimum when it is feasible, and eliminate equalities
   * when its policy says so (design section 7). */
  flag = setup_daqp_main(&qp, &work, &res.setup_time,
                         DAQP_UPDATE_unconstrained | DAQP_UPDATE_eliminate);
  out->setup_flag = flag;
  out->setup_time = res.setup_time;
  if (flag < 0) {
    /* setup_daqp_main() has freed what it allocated (api.c): the
     * workspace, and the LDP through setup_daqp_ldp(). */
    out->exitflag = flag;
    out->iterations = 0;
    out->nodes = 0;
    out->n_prox = 0;
    out->reduced = 0;
    out->solve_time = 0;
    return;
  }

  daqp_solve(&res, &work);
  zqp_read_outcome(&work, &res, p->m, out);

  work.settings = NULL;
  free_daqp_workspace(&work);
  free_daqp_ldp(&work);
}
