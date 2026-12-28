/* --- binary ---------------------------------------------------------------- */

/* 1/2 x'Hx + f'x by hand, for the problem DAQP is given. */
static double daqp_objective(const double *H, const double *f, const double *x,
                             int n) {
  double v = 0;
  int i, j;
  for (i = 0; i < n; i++) {
    v += f[i] * x[i];
    for (j = 0; j < n; j++) v += 0.5 * x[i] * H[i * n + j] * x[j];
  }
  return v;
}

/* test-binary-check.R's mapping problem: n = 4, H zero but H[1][1] = 4,
 * f = (1, 2, 3, 4), binaries 0, 1 and 3 on (-1, 3), (0, 1) and (0, 1), x2
 * continuous on (-5, 5), and a binary row x0 + x1 on {0, 2}. */
typedef struct {
  double H[16], f[4], fu[4], reg[4], lo[5], up[5], A[4];
  int sense[5];
  zqp_problem p;
} mapping;

static void mapping_of(mapping *mp, int with_row) {
  const double lo[5] = {-1, 0, -5, 0, 0}, up[5] = {3, 1, 5, 1, 2},
               fu[4] = {1, 2, 3, 4}, A[4] = {1, 1, 0, 0};
  const int sense[5] = {DAQP_BINARY, DAQP_BINARY, 0, DAQP_BINARY, DAQP_BINARY};
  memset(mp, 0, sizeof(*mp));
  mp->H[1 * 4 + 1] = 4;
  memcpy(mp->lo, lo, sizeof(lo));
  memcpy(mp->up, up, sizeof(up));
  memcpy(mp->fu, fu, sizeof(fu));
  memcpy(mp->f, fu, sizeof(fu));
  memcpy(mp->A, A, sizeof(A));
  memcpy(mp->sense, sense, sizeof(sense));
  problem_of(&mp->p, 4, with_row ? 5 : 4, mp->H, mp->f, with_row ? mp->A : NULL,
             mp->lo, mp->up, mp->sense);
  mp->p.has_binary = 1;
  mp->p.reg = mp->reg;
  mp->p.f_user = mp->fu;
  mp->p.user_fval_bound = 10;
  mp->p.user_abs_subopt = 0.25;
  /* As zqp_pack.c does. */
  zqp_regularise_binaries(&mp->p);
  zqp_form_costs(&mp->p);
}

/* min 1/2 x0^2 - 0.3 x0 - x1 over x0 in {0, 1}, x1 in [-5, 5] and
 * x0 + x1 <= 4.5: H is singular, so DAQP takes the proximal path. The leaf
 * of x0 = 0 is (0, 4.5), value -4.5; that of x0 = 1 is (1, 3.5), -3.3. */
typedef struct {
  double H[4], f[2], A[2], lo[3], up[3];
  int sense[3];
  zqp_problem p;
} pair;

static void pair_of(pair *pp) {
  const double H[4] = {1, 0, 0, 0}, f[2] = {-0.3, -1}, A[2] = {1, 1},
               lo[3] = {0, -5, -DAQP_INF}, up[3] = {1, 5, 4.5};
  const int sense[3] = {DAQP_BINARY, 0, 0};
  memcpy(pp->H, H, sizeof(H));
  memcpy(pp->f, f, sizeof(f));
  memcpy(pp->A, A, sizeof(A));
  memcpy(pp->lo, lo, sizeof(lo));
  memcpy(pp->up, up, sizeof(up));
  memcpy(pp->sense, sense, sizeof(sense));
  problem_of(&pp->p, 2, 3, pp->H, pp->f, pp->A, pp->lo, pp->up, pp->sense);
  pp->p.has_binary = 1;
}

/* Every array of two models' problems, to the bit. */
static int same_problem(const zqp_problem *a, const zqp_problem *b) {
  const size_t n = (size_t)a->n, m = (size_t)a->m;
  return memcmp(a->H, b->H, n * n * sizeof(double)) == 0 &&
         memcmp(a->f, b->f, n * sizeof(double)) == 0 &&
         memcmp(a->A, b->A, (m - n) * n * sizeof(double)) == 0 &&
         memcmp(a->blower, b->blower, m * sizeof(double)) == 0 &&
         memcmp(a->bupper, b->bupper, m * sizeof(double)) == 0 &&
         memcmp(a->sense, b->sense, m * sizeof(int)) == 0;
}

static int same_outcome(const zqp_outcome *a, const zqp_outcome *b, int n,
                        int m) {
  return a->exitflag == b->exitflag && a->iterations == b->iterations &&
         a->nodes == b->nodes && a->n_prox == b->n_prox &&
         memcmp(a->x, b->x, (size_t)n * sizeof(double)) == 0 &&
         memcmp(a->lam, b->lam, (size_t)m * sizeof(double)) == 0;
}

static int test_binary(void) {
  const char *g = "binary";
  int start = failures, i;
  char msg[160];

  /* Exact regularisation: delta = 4, H's largest diagonal entry, for
   * binaries 0 and 3, whose rows and columns of H are zero; binary 1 has
   * curvature of its own. f moves by delta (l + u) / 2, the constant is
   * delta l u / 2 summed, -6, and fval_bound is the caller's less it. */
  {
    mapping mp;
    const double x[4] = {3, 0.5, 1, 1}, off[4] = {1, 0.5, 1, 1};
    int diag_ok = 1;
    mapping_of(&mp, 0);
    check(mp.reg[0] == want(4) && mp.reg[1] == 0 && mp.reg[2] == 0 &&
              mp.reg[3] == 4,
          g, "reg: delta for the binaries with no curvature, 0 elsewhere");
    for (i = 0; i < 16; i++)
      if (mp.H[i] != (i == 0 || i == 5 || i == 15 ? 4 : 0)) diag_ok = 0;
    check(diag_ok, g, "H: delta on the regularised binaries' diagonal");
    check(mp.f[0] == want(1 - 4) && mp.f[1] == 2 && mp.f[2] == 3 &&
              mp.f[3] == 4 - 2 && mp.fu[0] == 1 && mp.fu[3] == 4,
          g, "f: the caller's less delta (l + u) / 2, f_user the caller's");
    check(mp.p.reg_const == want(-6) && mp.p.settings.fval_bound == 16 &&
              mp.p.settings.abs_subopt == 0.25 && mp.p.f_exp == 0,
          g, "the constant, fval_bound less it, abs_subopt, no exponent");
    /* At the binaries' sides DAQP's objective plus the constant is the
     * caller's, 11.5 at x by hand; off them, the term is delta/2 (x - l)
     * (x - u), -8 at x0 = 1. */
    check(zqp_objective(&mp.p, x) == want(11.5), g,
          "the caller's objective, regularisation left out");
    check(daqp_objective(mp.H, mp.f, x, 4) + mp.p.reg_const == want(11.5), g,
          "DAQP's objective plus the constant is the caller's at the sides");
    snprintf(msg, sizeof(msg), "off the sides, the term is -8: %g",
             daqp_objective(mp.H, mp.f, off, 4) + mp.p.reg_const -
                 zqp_objective(&mp.p, off));
    check(daqp_objective(mp.H, mp.f, off, 4) + mp.p.reg_const -
                  zqp_objective(&mp.p, off) ==
              want(-8),
          g, msg);
    /* No bound: fval_bound stays DAQP_INF. */
    mp.p.user_fval_bound = DAQP_INF;
    zqp_form_costs(&mp.p);
    check(mp.p.settings.fval_bound == DAQP_INF && mp.f[0] == -3, g,
          "fval_bound DAQP_INF stays, f is formed again from f_user");
  }

  /* A coupled binary keeps its row; with no curvature in H at all delta is
   * 0 and nothing moves; without reg nothing is done. */
  {
    mapping mp;
    double H0[16];
    memset(&mp, 0, sizeof(mp));
    mapping_of(&mp, 0);
    /* Redone from the caller's H with H[0][2] = H[2][0] = 0.5. */
    memset(mp.H, 0, sizeof(mp.H));
    mp.H[5] = 4;
    mp.H[2] = mp.H[8] = 0.5;
    mp.H[10] = 1;
    zqp_regularise_binaries(&mp.p);
    zqp_form_costs(&mp.p);
    check(mp.reg[0] == 0 && mp.reg[3] == want(4) && mp.H[0] == 0 &&
              mp.H[15] == 4 && mp.f[0] == 1 && mp.p.reg_const == 0,
          g, "a binary coupled through H is not regularised");
    memset(mp.H, 0, sizeof(mp.H));
    zqp_regularise_binaries(&mp.p);
    zqp_form_costs(&mp.p);
    check(mp.reg[0] == 0 && mp.reg[3] == 0 && mp.H[0] == 0 && mp.H[15] == 0 &&
              mp.f[0] == 1 && mp.f[3] == 4 &&
              mp.p.settings.fval_bound == want(DAQP_INF),
          g, "H zero: delta 0, nothing regularised");
    mp.H[5] = 4;
    memcpy(H0, mp.H, sizeof(H0));
    mp.p.reg = NULL;
    zqp_regularise_binaries(&mp.p);
    check(memcmp(H0, mp.H, sizeof(H0)) == 0 && perturb == 0, g,
          "without reg, H is untouched");
  }

  /* The leaf: each binary bound and row at its nearer side (the lower on a
   * tie), an equality; the caller's H and f; no binaries, no bound. */
  {
    mapping mp;
    const double x[4] = {2.9, 0.5, 1, 0.5};
    double qlo[5], qup[5], qH[16], H0[16], lo0[5], up0[5];
    int qsense[5], sense0[5], H_ok = 1;
    const double lo_want[5] = {3, 0, -5, 0, 2}, up_want[5] = {3, 0, 5, 0, 2};
    const int s_want[5] = {DAQP_ACTIVE + DAQP_IMMUTABLE,
                           DAQP_ACTIVE + DAQP_IMMUTABLE, 0,
                           DAQP_ACTIVE + DAQP_IMMUTABLE,
                           DAQP_ACTIVE + DAQP_IMMUTABLE};
    zqp_problem q;
    mapping_of(&mp, 1);
    memcpy(H0, mp.H, sizeof(H0));
    memcpy(lo0, mp.lo, sizeof(lo0));
    memcpy(up0, mp.up, sizeof(up0));
    memcpy(sense0, mp.sense, sizeof(sense0));
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = qH;
    zqp_fix_binaries(&mp.p, x, &q);
    check(max_abs_diff(qlo, lo_want, 5) == 0 &&
              max_abs_diff(qup, up_want, 5) == want(0),
          g, "the leaf's sides: x0 at 3, ties at the lower, the row at 2");
    check(memcmp(qsense, s_want, sizeof(s_want)) == 0, g,
          "the leaf's sense: fixed binaries an equality, the rest as given");
    for (i = 0; i < 16; i++)
      if (qH[i] != (i == 5 ? 4 : 0)) H_ok = 0;
    check(H_ok && q.H == qH && q.f == mp.fu && q.reg == NULL &&
              q.f_user == NULL && q.reg_const == 0,
          g, "the leaf is the caller's: H and f without regularisation");
    check(q.has_binary == 0 && q.settings.fval_bound == DAQP_INF &&
              q.blower == qlo && q.A == mp.A && q.n == 4 && q.m == 5,
          g, "the leaf has no binaries and no bound on its objective");
    check(memcmp(H0, mp.H, sizeof(H0)) == 0 &&
              memcmp(lo0, mp.lo, sizeof(lo0)) == 0 &&
              memcmp(up0, mp.up, sizeof(up0)) == 0 &&
              memcmp(sense0, mp.sense, sizeof(sense0)) == 0,
          g, "the problem the leaf came from is untouched");
  }

  /* Without reg the leaf shares H and f. */
  {
    pair pp;
    const double x[2] = {0.6, 3};
    double qlo[3], qup[3];
    int qsense[3];
    zqp_problem q;
    pair_of(&pp);
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    zqp_fix_binaries(&pp.p, x, &q);
    check(q.H == pp.H && q.f == pp.f && qlo[0] == 1 && qup[0] == want(1) &&
              qsense[0] == DAQP_ACTIVE + DAQP_IMMUTABLE && qsense[1] == 0 &&
              qlo[2] == -DAQP_INF && qup[2] == 4.5,
          g, "without reg the leaf shares H and f; x0 = 0.6 fixed at 1");
  }

  /* The gap, relative to the terms: at x_re = (0, 4.5) J = -4.5, the terms
   * 4.5; at (0, 4.5 - d) J = -4.5 + d. Straddled at ZQP_BNB_TOL. */
  {
    pair pp;
    const double re[2] = {0, 4.5};
    double bnb[2] = {0, 0}, gap;
    const double edge = ZQP_BNB_TOL * 4.5;
    pair_of(&pp);
    bnb[1] = 4.5 - edge * (1 + 1e-6);
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    snprintf(msg, sizeof(msg), "past ZQP_BNB_TOL by a part in 1e6: %.9g", gap);
    check(gap > want(ZQP_BNB_TOL) && fabs(gap / ZQP_BNB_TOL - 1 - 1e-6) < 1e-7,
          g, msg);
    bnb[1] = 4.5 - edge * (1 - 1e-6);
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    snprintf(msg, sizeof(msg), "below ZQP_BNB_TOL by a part in 1e6: %.9g", gap);
    check(!(gap > ZQP_BNB_TOL) && fabs(gap / ZQP_BNB_TOL - 1 + 1e-6) < 1e-7,
          g, msg);
    /* An incumbent below its leaf: negative, over its own larger terms. */
    bnb[1] = 4.5 + 0.5;
    gap = zqp_incumbent_gap(&pp.p, bnb, re);
    check(fabs(gap - want(-0.5 / 5)) < 1e-15, g,
          "an incumbent below its leaf: -d over its own terms");
    bnb[1] = DAQP_INF * 2;
    check(isnan(zqp_incumbent_gap(&pp.p, bnb, re)) != perturb, g,
          "not finite: NaN");
    bnb[1] = 0;
    pp.f[0] = pp.f[1] = 0;
    check(zqp_incumbent_gap(&pp.p, bnb, bnb) == want(0), g,
          "every term 0: 0");
  }

  /* With reg the gap and the objective are the caller's: from (3, 0.5, 1, 1),
   * J = terms = 11.5, to (3, 0.5, 1, 0), 7.5: the gap is 4 / 11.5. */
  {
    mapping mp;
    const double bnb[4] = {3, 0.5, 1, 1}, re[4] = {3, 0.5, 1, 0};
    mapping_of(&mp, 0);
    check(fabs(zqp_incumbent_gap(&mp.p, bnb, re) - want(4 / 11.5)) < 1e-15, g,
          "with reg, the gap in the caller's terms");
  }

  /* D23's exponent undone: the caller's objective to the bit. */
  {
    double f[2] = {-3e-7, 1.5e-7}, x[2] = {1, 3};
    const double v = -3e-7 * 1 + 1.5e-7 * 3;
    zqp_problem p;
    problem_of(&p, 2, 2, NULL, f, NULL, NULL, NULL, NULL);
    zqp_form_costs(&p);
    check(p.f_exp == 22 && zqp_objective(&p, x) == want(v), g,
          "a scaled LP's objective is the caller's");
  }

  /* Through DAQP: branch and bound on the proximal path, then the leaf of
   * its incumbent, solved again, is (0, 4.5); the problem it came from is
   * untouched. */
  {
    pair pp;
    zqp_outcome out, leaf;
    double qlo[3], qup[3], H0[4], f0[2], A0[2], lo0[3], up0[3];
    const double x_want[2] = {0, 4.5};
    int qsense[3];
    zqp_problem q;
    pair_of(&pp);
    outcome_alloc(&out, 2, 3);
    outcome_alloc(&leaf, 2, 3);
    zqp_run_once(&pp.p, &out);
    check((out.exitflag == DAQP_EXIT_OPTIMAL ||
           out.exitflag == DAQP_EXIT_OPTIMAL_INEXACT) &&
              out.n_prox > 0 && fabs(out.x[0]) < 1e-6,
          g, "branch and bound on the proximal path: x0 = 0");
    memcpy(H0, pp.H, sizeof(H0));
    memcpy(f0, pp.f, sizeof(f0));
    memcpy(A0, pp.A, sizeof(A0));
    memcpy(lo0, pp.lo, sizeof(lo0));
    memcpy(up0, pp.up, sizeof(up0));
    q.blower = qlo;
    q.bupper = qup;
    q.sense = qsense;
    q.H = NULL;
    zqp_fix_binaries(&pp.p, out.x, &q);
    zqp_run_once(&q, &leaf);
    snprintf(msg, sizeof(msg), "the leaf, solved: flag %d, x (%.17g, %.17g)",
             leaf.exitflag, leaf.x[0], leaf.x[1]);
    check(leaf.exitflag == DAQP_EXIT_OPTIMAL &&
              max_abs_diff(leaf.x, x_want, 2) <= want(1e-9),
          g, msg);
    check(memcmp(H0, pp.H, sizeof(H0)) == 0 && memcmp(f0, pp.f, sizeof(f0)) == 0 &&
              memcmp(A0, pp.A, sizeof(A0)) == 0 &&
              memcmp(lo0, pp.lo, sizeof(lo0)) == 0 &&
              memcmp(up0, pp.up, sizeof(up0)) == 0,
          g, "the re-solve reads the problem and writes nothing of it");
    snprintf(msg, sizeof(msg), "the gap is finite: %g",
             zqp_incumbent_gap(&pp.p, out.x, leaf.x));
    check(isfinite(zqp_incumbent_gap(&pp.p, out.x, leaf.x)) != perturb, g, msg);
    outcome_free(&out);
    outcome_free(&leaf);
  }

  /* A model the re-solve ran on is its twin's to the bit: its problem, and
   * its next warm solve after the same update. */
  {
    pair pp;
    zqp_model *ma, *mb;
    pair_of(&pp);
    ma = zqp_model_alloc();
    mb = zqp_model_alloc();
    if (check(ma != NULL && mb != NULL && zqp_model_init(ma, &pp.p) &&
                  zqp_model_init(mb, &pp.p) && zqp_model_setup(ma, NULL) >= 0 &&
                  zqp_model_setup(mb, NULL) >= 0,
              g, "twin models")) {
      zqp_outcome oa, ob, leaf;
      double qlo[3], qup[3];
      int qsense[3];
      zqp_problem q;
      outcome_alloc(&oa, 2, 3);
      outcome_alloc(&ob, 2, 3);
      outcome_alloc(&leaf, 2, 3);
      zqp_model_solve(ma, &oa);
      zqp_model_solve(mb, &ob);
      check(same_outcome(&oa, &ob, 2, 3) && oa.n_prox > 0, g,
            "twins solve alike, on the proximal path");
      q.blower = qlo;
      q.bupper = qup;
      q.sense = qsense;
      q.H = NULL;
      zqp_fix_binaries(&ma->p, oa.x, &q);
      zqp_run_once(&q, &leaf);
      check(same_problem(&ma->p, &mb->p), g,
            "the re-solve leaves the model's problem as it was");
      ma->p.f[1] = want(-0.9);
      mb->p.f[1] = -0.9;
      zqp_form_costs(&ma->p);
      zqp_form_costs(&mb->p);
      check(zqp_model_update(ma, DAQP_UPDATE_v) >= 0 &&
                zqp_model_update(mb, DAQP_UPDATE_v) >= 0,
            g, "twins updated");
      outcome_free(&oa);
      outcome_free(&ob);
      outcome_alloc(&oa, 2, 3);
      outcome_alloc(&ob, 2, 3);
      zqp_model_solve(ma, &oa);
      zqp_model_solve(mb, &ob);
      check(same_outcome(&oa, &ob, 2, 3), g,
            "the next warm solve is the twin's, bit for bit");
      outcome_free(&oa);
      outcome_free(&ob);
      outcome_free(&leaf);
    }
    zqp_model_free(ma);
    zqp_model_free(mb);
  }

  /* A model with reg: its reg and f_user are its own copies, and f is
   * formed from them again. With a row, nine allocations: the model, H, f,
   * A, the sides, the sense, reg and f_user; each failed in turn. */
  {
    pair pp;
    double reg[2], fu[2];
    zqp_model *mdl;
    int fail_at;
    pair_of(&pp);
    pp.H[0] = 0;
    pp.H[3] = 1;
    memcpy(fu, pp.f, sizeof(fu));
    pp.p.reg = reg;
    pp.p.f_user = fu;
    zqp_regularise_binaries(&pp.p);
    zqp_form_costs(&pp.p);
    check(reg[0] == 1 && reg[1] == 0 && pp.H[0] == 1 && pp.f[0] == -0.3 - 0.5,
          g, "x0 with no curvature, regularised with delta 1");
    mdl = zqp_model_alloc();
    if (check(mdl != NULL && zqp_model_init(mdl, &pp.p), g, "a model with reg")) {
      check(mdl->p.reg != reg && mdl->p.f_user != fu &&
                mdl->p.reg[0] == 1 && mdl->p.reg[1] == 0 &&
                mdl->p.f_user[0] == -0.3 && mdl->p.f_user[1] == -1 &&
                mdl->p.reg_const == 0,
            g, "its reg and f_user are copies");
      mdl->p.f_user[0] = 2;
      zqp_form_costs(&mdl->p);
      check(mdl->p.f[0] == want(2 - 0.5) && pp.f[0] == -0.8, g,
            "its f is formed from its own f_user");
    }
    zqp_model_free(mdl);
    for (fail_at = 1; fail_at <= 10; fail_at++) {
      int made;
      zqp_model_fail_alloc(fail_at);
      mdl = zqp_model_alloc();
      made = mdl != NULL && zqp_model_init(mdl, &pp.p);
      if (fail_at <= 9) {
        snprintf(msg, sizeof(msg), "with reg, allocation %d fails", fail_at);
        check(made == (perturb ? 1 : 0), g, msg);
      } else {
        check(made && mdl->p.reg != NULL && mdl->p.f_user != NULL, g,
              "with reg, a tenth allocation fails nothing");
      }
      zqp_model_free(mdl);
    }
    zqp_model_fail_alloc(0);
  }

  printf("%s %s: exact regularisation by hand; the leaf, its gap at"
         " ZQP_BNB_TOL and its solve; a model the re-solve ran on as its"
         " twin\n",
         verdict(start), g);
  return failures - start;
}

