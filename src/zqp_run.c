/* zqp_run.c: one solve from setup to free, with no R in between.
 *
 * Every byte DAQP allocates is allocated and freed in zqp_run_once(), or
 * in zqp_run_leaves() for a branch and bound's neighbouring leaves
 * (zuqp#40). The file includes none of R's headers, so nothing here can
 * raise an R error or be interrupted by one while DAQP owns memory (design
 * section 12): R allocates the result only after this returns. */
#include <stdlib.h>
#include <string.h>

/* daqp_update_ldp(), for the leaves' shared workspace (zuqp#40). */
#define ZQP_DAQP_UTILS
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

void zqp_daqp_solve(DAQPResult *res, DAQPWorkspace *work, double offset) {
  int iter, nodes;
  double t;
  work->fval_offset = offset;
  daqp_solve(res, work);
  if (res->exitflag != DAQP_EXIT_UNBOUNDED) return;
  iter = res->iter;
  nodes = res->nodes;
  t = res->solve_time;
  daqp_solve(res, work);
  res->iter += iter;
  res->nodes += nodes;
  res->solve_time += t;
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

  zqp_daqp_solve(&res, &work, zqp_fval_offset(p));
  zqp_read_outcome(&work, &res, p->m, out);

  work.settings = NULL;
  free_daqp_workspace(&work);
  free_daqp_ldp(&work);
}

/* A leaf DAQP did not solve: its flag, and no counts. */
static void unsolved(zqp_outcome *out, int flag) {
  out->exitflag = flag;
  out->iterations = 0;
  out->nodes = 0;
  out->n_prox = 0;
  out->reduced = 0;
  out->solve_time = 0;
}

int zqp_run_leaves(const zqp_problem *q, const zqp_outcome *o,
                   const int *flip, const double *side, int k,
                   zqp_problem *r, zqp_outcome *outs) {
  DAQPProblem qp;
  DAQPWorkspace work;
  DAQPResult res;
  double eps = 0;
  int i, j, flag, ready = 0;
  const int m = q->m;

  if (q->H == NULL) {
    /* An LP's leaves, each in a workspace of its own, which was faster
     * than one shared (the expert's timing, zuqp#40). */
    memcpy(r->sense, q->sense, (size_t)m * sizeof(int));
    for (j = 0; j < k; j++) {
      zqp_flip_leaf(q, flip[j], side[j], r);
      zqp_run_once(r, &outs[j]);
      if (outs[j].setup_flag == ZQP_EXIT_NO_MEMORY) return ZQP_EXIT_NO_MEMORY;
    }
    return 1;
  }

  /* Zeroed before setup, as in zqp_run_once(). */
  memset(&qp, 0, sizeof(qp));
  memset(&work, 0, sizeof(work));
  for (j = 0; j < k; j++) {
    zqp_outcome *out = &outs[j];
    zqp_flip_leaf(q, flip[j], side[j], r);
    memset(&res, 0, sizeof(res));
    res.x = out->x;
    res.lam = out->lam;
    out->setup_flag = 1;
    out->setup_time = 0;
    if (!ready) {
      /* Warm from q's solution: the working set its leaf ended with, its
       * equalities (the fixed binaries among them) as they are. */
      for (i = 0; i < m; i++) {
        r->sense[i] = q->sense[i];
        if (!(q->sense[i] & DAQP_IMMUTABLE) && o->active[i])
          r->sense[i] |= DAQP_ACTIVE | (o->lower[i] ? DAQP_LOWER : 0);
      }
      qp.n = r->n;
      qp.m = r->m;
      qp.ms = r->ms;
      qp.H = r->H;
      qp.f = r->f;
      qp.A = r->A;
      qp.bupper = r->bupper;
      qp.blower = r->blower;
      qp.sense = r->sense;
      /* zuqp owns the settings (design section 12); r's are each leaf's,
       * formed in place, at the same address. */
      work.settings = &r->settings;
      /* As a model: warm from the sense given, nothing eliminated, so that
       * later updates of the sides keep the working set. */
      flag = setup_daqp_main(&qp, &work, &res.setup_time, 0);
      out->setup_flag = flag;
      out->setup_time = res.setup_time;
      if (flag < 0) {
        /* setup_daqp_main() freed what it allocated; the next leaf sets
         * up again. */
        memset(&work, 0, sizeof(work));
        unsolved(out, flag);
        continue;
      }
      if (!zqp_daqp_allocated(&work, &qp)) {
        work.settings = NULL;
        free_daqp_workspace(&work);
        free_daqp_ldp(&work);
        out->setup_flag = ZQP_EXIT_NO_MEMORY;
        unsolved(out, ZQP_EXIT_NO_MEMORY);
        return ZQP_EXIT_NO_MEMORY;
      }
      /* As a model's qp.sense (D12): the working set carries over. */
      qp.sense = work.sense;
      eps = r->settings.eps_prox;
      ready = 1;
    } else {
      int mask = DAQP_UPDATE_d;
      /* A new eps_prox is a new factor (zuqp#50), and DAQP needs the sense
       * with it. */
      if (r->settings.eps_prox != eps)
        mask |= DAQP_UPDATE_Rinv | DAQP_UPDATE_v | DAQP_UPDATE_sense;
      eps = r->settings.eps_prox;
      flag = daqp_update_ldp(mask, &work, &qp);
      if (flag < 0) {
        /* DAQP keeps the update pending and forms it with the next. */
        unsolved(out, flag);
        continue;
      }
    }
    zqp_daqp_solve(&res, &work, zqp_fval_offset(q));
    zqp_read_outcome(&work, &res, m, out);
  }
  if (ready) {
    work.settings = NULL;
    free_daqp_workspace(&work);
    free_daqp_ldp(&work);
  }
  return 1;
}
