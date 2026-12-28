## What changes for users

A branch and bound with a singular `H`, or of a mixed-integer LP, no longer reports a biased point (#35) or one that breaks a bound or a row (#37) as a success. This is D18 as amended, approved by the maintainer from the expert recommendation. DAQP stays unpatched (D19).

- **Re-solve check.** This runs after a branch and bound on the proximal path (`n_prox > 0`) that ends with flag 1 or 4.
  - Each binary bound and row is fixed at the incumbent's side: the nearer one, or the lower one on a tie.
  - That leaf is solved again with the caller's `H` and `f`, in a workspace of its own (`zqp_run_once()`), with the snap, polish and D23's check.
  - When the re-solve passes, its point is reported.
  - The result is `optimal_inexact` with `success = FALSE` when the re-solve fails, or when it beats the incumbent by more than **1e-8** of the objective's terms (`ZQP_BNB_TOL`). `code` stays DAQP's. `fval_bound`, `abs_subopt` and the tree are unchanged. A model's warm start is untouched.
- **Exact regularisation.** A binary whose row and column of `H` are all exactly 0 gets the term `delta/2 (x - l)(x - u)`.
  - `delta` is `H`'s largest diagonal entry.
  - `f` takes the linear part, and `fval_bound` is shifted by `sum delta l u / 2`.
  - `value` stays the caller's objective. `regularised` can now be `FALSE`.
  - A model forms `f` again after updates of `f` or the sides, and regularises again after an update of `H`.
- **Documented miss:** a wrong binary choice. The re-solve certifies the incumbent's leaf, not the choice of leaf. This is tracked in #40, which is new.

## Why: the cause (#35 and #37 share it)

`daqp_bnb_prox()` (`daqp_prox.c:593-656`) regularises once, with `prox_weight()`'s fixed weights: `1/w^2` for a box of width `w`, and 1 for a direction with no finite bound. Each issue sits at one end of that weight.

- **#35:** the unit weight biases the incumbent when costs are small.
- **#37:** a wide box's weight is tiny (3.2e-20 at `w = 1e7`).
  - `prox_rescale()` then scales the box's bound and its row by 1.78e-10, so a violation of 1,833 passes `primal_tol` in the normalised space.
  - This reproduces in `daqp_quadprog()` alone, with instrumented DAQP, so the snap and polish are ruled out. The root node is integer-feasible.
  - At `b3 = 1e6`, `x1 = -1.77` is the active-residual amplification described at `auxiliary.c:852-856`.

## Evidence

**Threshold 1e-8**, measured against enumeration with HiGHS leaves:

- **Right results stay well below it.**
  - The suite's 88 re-solves outside `test-binary-check.R`: at most 8.0e-11.
  - 150 random MILPs: at most 7.0e-10.
  - The expert's sweep, 300 MIQPs with a rank-deficient `H` at cost scales 1, 1e-3 and 1e-6: every right result has a gap, and an error of DAQP's own, of at most 1.4e-9.
- **Every flagged result was really off.** All 28 incumbents the check flags were 4.4e-8 to 8.8e-6 of the terms from the optimum, which is at least 1.8% of the value.
- **No status changes in the existing suite.** I logged 1,391 solves in 12 files, including `test-binary.R`, `test-semidefinite.R`, `test-small-costs.R` and `test-maros-meszaros.R`:
  - Status and success are the same on `main` and on this branch.
  - Nine values move, by at most 2.4e-10 relative (the leaf's optimum).
  - The Maros–Mészáros tiers have no binaries, so neither remedy runs on them.

**`delta` = the largest diagonal entry of `H`.**

- Any `delta > 0` is exact, and this one scales with `H`.
- A larger `delta` weakens the relaxation, since the term is `-delta (u - l)^2 / 8` at the midpoint. At 0.01, 1, 100 and 1e4 times the entry:
  - 120 indicator MIQPs took 522, 793, 1,091 and 1,138 nodes, all right.
  - Klee–Minty with `H = diag(0,1,0)` had 18, 21, 20 and 19 successes out of 60.
- On 240 indicator MIQPs: 10 wrong successes before the change (up to 316% off), and 235 of 235 right after it.

**Cost.** At n = 20, with 4 binaries, `H` of rank 10 and 6 rows, the median solve is 0.225 ms before and 0.252 ms after. That adds 0.019 to 0.032 ms per problem.

**What it still misses (#40).**

- 3 of the expert's 300 are wrong successes: off by 95%, 16% and 0.86% of the value, with right leaves.
- 1 of a 180-case Klee–Minty grid (`b3 = 1e7`, costs times 0.01, boxed): the incumbent is infeasible and below its leaf, so the one-sided check passes. On `main`, the same grid has 88 wrong successes.

## #37

It has the same cause as #35, and this remedy covers it. Its reported cases (`H = diag(0,1,0)`, `x3` boxed, unit costs) now come out as follows:

- `b3 = 1e6`: `optimal_inexact` without success, with the right point.
- `b3 = 1e7`: `optimal`, right.
- `b3 = 1e5`: `cycling`.

No bound or row violation is reported as a success anywhere in the grid or the sweeps. The largest violation among successes is 3.7e-10. The cases are in `test-binary-check.R`'s Klee–Minty test.

## Tests

Every new test fails on `main` (2f0b0e8): its raw fields and statuses do not exist there. The named mutations below were each applied alone and seen to fail the test.

| Test | Oracle | Seen failing |
| --- | --- | --- |
| `test-binary-check.R`: Klee–Minty with a binary is never a wrong success, at any scale or bound | leaves by hand (`km_leaf()`, whose KKT conditions are checked by hand in `test-helpers.R`); feasibility of every success | `main`: 19 wrong successes, #37's `b3` = 1e5, 1e6 and 1e7 among them. Mutations: no re-solve, point not reported, failed re-solve passes, leaf keeps regularisation, side choice flipped, no exact regularisation |
| … indicators with no curvature reach the enumerated optimum at every scale | enumeration with `solve.QP()` leaves (`indicator_leaf()`) | `main`: 3 wrong successes at 1e-4 and 1e-6. Mutation: no exact regularisation |
| … the incumbent's leaf is re-solved, and its point reported | made-up outcomes, with the gap by hand straddling 1e-8 by a part in 1e6 | no re-solve, point not reported, side choice, no exact regularisation |
| … an incumbent whose leaf fails the re-solve keeps its point, without success | an infeasible leaf by hand; Klee–Minty at 1e-7 | no re-solve, failed re-solve passes, side choice |
| … a binary row is fixed at the incumbent's nearer side | optimum by hand: (1.25, 0.75), -0.5625 | two-sided check, point not reported, no re-solve, side choice |
| … a model updated to a case the re-solve flags keeps its warm start | cold solve and Klee–Minty leaves | no re-solve, no exact regularisation, side choice |
| … exact regularisation is what DAQP receives, and only for binaries with no curvature | `H`, `f` and `fval_bound` by hand, through `daqp_view()` | no exact regularisation, `fval_bound` shift dropped |
| … exact regularisation keeps the caller's objective, `fval_bound` and model updates | enumeration and the cold solve, after updates of `f`, the sides and `H` | no exact regularisation, `fval_bound` shift dropped, model does not re-form `f`, model does not re-regularise on an `H` update (undetected until the two `H` updates were added) |
| `test-model-state.R`: a model whose allocation fails is refused and freed (a binary QP's 9 allocations) | allocation count and optimum by hand | `reg` never allocated |
| `test-helpers.R`: `km_leaf()`, `indicator_miqp()`, `indicator_leaf()`, `wrong_success()` | hand KKT duals and `lp_vertex_optimum()`; the family's structure; a leaf by hand; made-up results | `x3 = b3 - 4 x1`; binaries not zeroed; leaf valued with the shifted `H`; feasibility check dropped |
| `test-result.R`: `format()` says when DAQP's optimum failed zuqp's check | the expected strings | `main`'s message |
| `ctest/zqp-test.c` `binary` group: regularisation, objective, leaf, gap, a leaf solved through DAQP, twin models bit for bit, 9 allocations failed in turn | all by hand | `--perturb` canary (6 of 6 groups); mutations: `fval_bound` shift, regularisation left in the objective, leaf keeps regularisation, side choice, no coupling check, linear part, gap over one point's terms |

## Checks run

- `devtools::test(shuffle = TRUE)` with `NOT_CRAN`: 258 tests, 0 failures, 0 skips.
- `devtools::check()`: 0 errors, 0 warnings, 0 notes.
- `make -C ctest`, `make -C ctest canary` and `make -C ctest sanitize` all pass.
- markdownlint finds no new issues: the 35 MD013 table lines it reports are on `main` too.

Labelled `full-ci`. The gctorture timing (quick step 600) will be added once CI has run.

🤖 Generated with [Claude Code](https://claude.com/claude-code)
