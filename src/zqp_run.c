/* zqp_run.c: one solve from setup to free, with no R in between.
 *
 * Every byte DAQP allocates is allocated and freed in zqp_run_once(). The
 * file includes none of R's headers, so nothing here can raise an R error
 * or be interrupted by one while DAQP owns memory (design section 12): R
 * allocates the result only after this returns. */
#include <stdlib.h>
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

/* The test hook of zqp_daqp_drop_v(). */
static int drop_v_in = 0;

void zqp_daqp_drop_v(int k) {
  drop_v_in = k;
}

/* Every array of allocate_daqp_workspace(), allocate_daqp_ldp() and
 * setup_daqp_bnb() at v0.12.1 (api.c): the iterates; scaling, M, dupper,
 * dlower and sense always; Mu with general rows; Rinv, or RinvD for a
 * diagonal H, with H; v, as f is never NULL (D22); and the branch and
 * bound's arrays with binaries. Without that check a null v reads as "no
 * f" (utils.c:687). After equality elimination the LDP's arrays and
 * dimensions are the reduced problem's, which setup made in their place. */
int zqp_daqp_allocated(DAQPWorkspace *w, const DAQPProblem *qp) {
  if (drop_v_in > 0 && --drop_v_in == 0) {
    free(w->v);
    w->v = NULL;
  }
  if (w->lam == NULL || w->lam_star == NULL || w->WS == NULL ||
      w->D == NULL || w->xldl == NULL || w->zldl == NULL || w->L == NULL ||
      w->u == NULL || w->xold == NULL || w->prox_mask == NULL)
    return 0;
  /* Sized by the LDP's own n and m, which elimination can make 0, where
   * malloc(0) may return NULL. */
  if (w->m > 0 && (w->scaling == NULL || w->dupper == NULL ||
                   w->dlower == NULL || w->sense == NULL))
    return 0;
  if (w->n > 0 && w->m > w->ms && (w->M == NULL || w->Mu == NULL)) return 0;
  if (w->n > 0 && w->v == NULL) return 0;
  if (w->n > 0 && qp->H != NULL && w->Rinv == NULL && w->RinvD == NULL)
    return 0;
  if (w->bnb != NULL) {
    const DAQPBnB *b = w->bnb;
    if (b->bin_ids == NULL || b->tree == NULL || b->tree_WS == NULL ||
        b->fixed_ids == NULL || b->root_WS == NULL || b->RinvD == NULL ||
        b->reg == NULL || b->xtmp == NULL || b->mark == NULL)
      return 0;
  }
  return 1;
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
  if (!zqp_daqp_allocated(&work, &qp)) {
    /* An array setup should have made is missing (zuqp#38): DAQP's own
     * free functions take what there is, zuqp's settings excepted. */
    work.settings = NULL;
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
    out->setup_flag = out->exitflag = ZQP_EXIT_NO_MEMORY;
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
