# Notes for #35 and #37 (branch `fix-35-bnb`, PR #41)

Scratch notes kept while fixing #35 and #37, saved here so that they
survive the scratch clone. The decisions and the evidence that matter are
in design §8 (D18 as amended); this file has the raw measurements, the
run IDs and the scripts (`fix-35/`), which ran from a clone's root with
`work/` holding them and `../zuqp35-lib` (main at 2f0b0e8) and
`../zuqp35-lib-fix` (this branch, `R CMD INSTALL --preclean`) as
libraries.

## State on 2026-12-28

- Commits 48df557 (code and tests) and 29901b9 (docs) are on PR #41,
  labelled `full-ci`. Every check on 29901b9 passed except native-checks'
  valgrind and gcc-asan, still running when the user paused.
- Issue #40 filed: the remaining wrong-binary successes (two kinds), with
  the two-sided option measured.
- #35 and #37 not yet commented; drafts are `fix-35/comment-35.md` and
  `fix-35/comment-37.md`.

## Running notes


- 2026-12-28: fresh clone at 2f0b0e8, branch fix-35-bnb. Lib at ../zuqp35-lib (main build).

## #37 cause (DAQP alone, exp35/c/variants mode 3, instrumented)
- Reproduces in DAQP's daqp_quadprog() without zuqp: x1=-1.77 (b3=1e6), x3=1.00018e7 (b3=1e7), so not the snap/polish.
- daqp_bnb_prox weigh=1: eps=3.16e-6 (from H22/prox_weight=1), x3's reg = eps*prox_weight(3) = eps/b3^2 (3.2e-20 at 1e7).
  Root node (nodes=1) returns the infeasible point; violation hidden by LDP row scaling (hypothesis; verify).

## Calibration (R prototype work/proto.R; HiGHS leaves; err>1e-8 = wrong)
- KM (work/cal-km.out): one-sided leaves box3 H1 b3=1e7 wrong (x1=1, err 4.0e-7) reported success; two-sided flags it.
  exact reg (delta=max diag H) turns box3 H1 b3=1e5 into `cycling`.
- S3 MILP 150 (seed 11): all correct; max |gap| among correct 7.0e-10; no flags.
- S2 indicator 240 (seed 5): no reg: 10 wrong successes not caught (wrong binary); max |gap| correct 3.0e-10.
  with reg: 235/235 correct, all code 1, max err 5.2e-10, max |gap| 3.0e-10.

## TDD
- test-binary-check.R v0 (KM analytic leaves; indicator family seed 24, 6/scale): both FAIL on main 2f0b0e8
  (KM: 19 wrong successes incl. #37's boxed b3=1e5/1e6/1e7; indicator: 3 wrong successes at 1e-4, 1e-6).
- First C build: KM boxed singular s=1e-6/1e-7 were wrong successes because the re-solve kept exact
  regularisation: its linear term (delta/2 on the fixed binary) inflated D23's scale (kkt 2e-6 vs 0.25).
  Fix: the re-solve is the caller's leaf (H without reg, f_user). All 8 tests of test-binary-check.R pass.

## Status log, main vs fix (2026-12-28)

work/status-log.R over 12 test files, 1391 solves each (main lib ../zuqp35-lib, fix ../zuqp35-lib-fix).
- status or success changed: 0.
- value changed by more than 1e-12 relative: 9 (8 in test-binary.R, 1 in test-edge.R), all re-solve points,
  largest relative change 2.4e-10 (test-binary #59), signs mixed: the leaf's own optimum, not a different binary.

## C-build calibration (work/cal-c.R, load_all of the branch; oracle enumerate_binaries + HiGHS leaf)

- S3 MILP 150 seed 11: 150 re-solved, 0 flagged, 0 wrong successes; |gap| max 7.0e-10 (99% 4.3e-10).
- S2 indicators 240 seed 5: exact regularisation makes H positive definite, so no proximal path and no re-solve;
  235/235 with an oracle right, 0 wrong successes (main: 10 wrong successes, up to 316% off).
- S1 expert m2 (rank-deficient H, costs 1, 1e-3, 1e-6) 300 seed 43: 300 re-solved, 28 flagged (gap > 1e-8).
  Every flagged incumbent was off: DAQP's own value above the enumerated optimum by 4.4e-8 to 8.8e-6 of the terms
  (1.8% or more of the value). Right successes: DAQP's error at most 1.4e-9 of the terms; gap at most 1.4e-9.
  Min gap over all -1.0e-9 (no incumbent beat its leaf by 1e-8). Wrong successes left: 3 (j 68, 194 at 1e-6,
  238 at 1e-3), all a wrong binary with the leaf right (gap 7.6e-9, 1.5e-9, 2.2e-12), errors 95%, 16%, 0.86% of
  the value, 6.2e-7, 1.5e-8, 1.6e-6 of the terms.
- Threshold 1e-8: between 1.4e-9 (largest among right, suite 8.0e-11) and 4.4e-8 (smallest among wrong).

## Timing (work/timing.R, n = 20, 4 binaries, rank 10, 6 rows, 20 problems, bench median, min of 4 runs)

- main 0.225 ms, fix 0.252 ms; added per problem median 0.024 ms (0.019 to 0.032).
- Caution: an install that reused load_all's -O0 objects showed +0.4 ms; R CMD INSTALL --preclean fixed it
  (continuous solves then equal: 0.201 vs 0.200 ms singular, 0.187 vs 0.188 PD).

## Named mutations (work/mutate.py on ctest; work/mutate-r.py + work/run-mut.sh on test-binary-check.R)

ctest binary group fails under: fval-shift, reg-in-objective, leaf-keeps-reg, side-choice (< for <=),
no-coupling-check, linear-part, gap-terms-one-point. ctest canary: 6 of 6 groups move. make sanitize ok.
R (test numbers of test-binary-check.R):
- two-sided (fabs(gap)): 5 (binary row)
- no-report (no memcpy): 1, 3, 5
- no-resolve: 1, 3, 4, 5, 6
- resolve-fail-passes: 1, 4
- no-reg (pack): 1, 2, 3, 6, 7, 8
- model-no-reform: 8
- model-no-rereg: 8, after adding two H updates (was NOT DETECTED before)
- fval-shift: 7, 8
- leaf-keeps-reg: 1
- side-choice (> for <=): 1, 3, 4, 5, 6

## #37 cases (work/c37-cases.R, KM x3 boxed, s = 1)
main: diag(0,1,0) 1e5 optimal viol 0.175; 1e6 inexact success x1 -1.77; 1e7 optimal x1 = 1 viol 1.83e3;
      diag(1,0,0) 1e5 viol 0.51; 1e7 viol 1.92e3 (all success TRUE). NULL: right.
fix:  diag(0,1,0) 1e5 cycling (no success); 1e6 optimal_inexact FALSE (point right); 1e7 optimal right;
      diag(1,0,0) 1e5 optimal right (re-solve point); 1e6 optimal_inexact FALSE (point right); 1e7 right. NULL right.
Instrumented DAQP (work/d37.c): scaling of x3's bound and row 3 1.78e-10 at b3 = 1e7 (1.78e-9 at 1e6, 1.78e-8
at 1e5); violations 1.82e3/1.83e3 pass primal_tol in the normalised space. Root node integer feasible (nodes 1).
Calibration violations among successes (fix lib): S1 3.7e-10, S2 1.6e-15, S3 2.1e-13.
- helper tests (test-helpers.R) fail under: km-leaf-x3, indicator-leaf-value (q's H), wrong-success-no-feas,
  indicator-miqp-no-zero. test-model-state alloc test fails with reg never allocated (pack `if (0 && ...)`).

## delta (exact regularisation)
- R prototype on main's DAQP, S2 240 seed 5: delta = 1e-4..1e4 x max diag(H) all 235/235 right, code 1.
- C build with a temporary multiplier (work/delta-c.R, reverted), KM diag(0,1,0) grid 60 cases | S2 120 cases:
  mult 0.01: 18 successes, 1 wrong, 2 cycling, nodes 90 | S2 wrong 0, nodes 522
  mult 1:    21 successes, 1 wrong, 1 cycling, nodes 121 | S2 wrong 0, nodes 793
  mult 100:  20 successes, 1 wrong, 1 cycling, nodes 141 | S2 wrong 0, nodes 1091
  mult 1e4:  19 successes, 0 wrong, 0 cycling, nodes 150 | S2 wrong 0, nodes 1138
  Larger delta weakens the relaxation (the term is -delta (u - l)^2 / 8 at the midpoint): more nodes.
  delta = max diag: most successes on KM, nodes in the middle. Chosen.

## KM grid (work/km-grid.R, 3 H x b3 {125,1e3,1e5,1e6,1e7} x s {1,.1,.01,1e-4,1e-6,1e-7} x box, 180 cases)
- main: 180 successes, 92 right, 88 wrong.
- fix: 85 successes, 84 right, 1 wrong (diag(0,1,0), b3 1e7, s 0.01, box: x1 = 1, err 4e-7; DAQP's incumbent
  (1, 0, 10000015.8) infeasible, beats its leaf: gap -2.4e-6; one-sided passes). 95 no success
  (40 re-solve failed D23, 54 gap > 1e-8, 1 cycling). 19 right on main lose success (s <= 1e-6, box).
- two-sided would flag 10 fix successes: the 1 wrong and 9 right (all incumbents that beat their leaf).
- suite min gap -1.9e-4 (test-binary-check's KM), test-binary.R -7.6e-11; S1 min -1.0e-9, S3 -5.6e-10.
- Filed zuqp#40 (remaining wrong-binary successes, two kinds) 2026-12-28.
- PR #41 opened 2026-12-28 (full-ci). Commits 48df557, 29901b9.
- CI on 29901b9: gctorture run 52254083643, test step 6m50s (quick-step 600 kept). Cancelled duplicates
  (opened + labeled): R-CMD-check 52254083550 -> 52254083941, native-checks 52254083517 -> 52254083963,
  platforms 52254083649 -> 52254083723, coverage 52254083600 -> 52254083935, gctorture 52254083716 -> 52254083643,
  vendor 52254083513 -> 52254083853, maros-meszaros 52254083712 -> 52254083566. assurance 52254083783, pkgdown 52254083775.
