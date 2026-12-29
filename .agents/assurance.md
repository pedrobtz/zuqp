# Assurance

How this package meets the shared `assurance.md` rules. CI checks this
file (r-actions `assurance.yml`), so keep the headings and table
columns as they are.

- **Statuses:** a cell is a fact, `gap #<issue>` or `n/a: <reason>`.
- **Kinds:** `compiled` (DAQP's C and zuqp's), `spec` (convex QP
  optimality, the KKT conditions, and `quadprog::solve.QP()`'s interface,
  which `qp_solve_quadprog()` reproduces) and `lifecycle` (a `qp_model()`
  is an external pointer to a DAQP workspace that outlives the call).
  Not `untrusted-input`: zuqp reads R vectors and parses no bytes; design
  open question 7 recommends shipping no problem-file reader, and this
  line changes if one is adopted. Not `emits`.
- **Gaps:** written 2026-12-26, before any code. Each points at the
  roadmap stage issue that fills it. Stage 0 (#5) added the native-check
  and gctorture callers on 2026-12-26. Stage 1 (#6) added `sanitizers`
  with DAQP's C on 2026-12-26, once there was C for UBSan to instrument
  (r-actions#68), and the vendored build's oracles. Stage 2 (#7) filled
  the rows of one-shot solves, duals, statuses, settings, the problem
  mapping and the inputs, and the limits it adds, on 2026-12-27. Stage 3
  (#8) filled the quadprog interface and `meq` rows on 2026-12-27.
  Stage 4 (#9) filled the warm-started models and the `qp_model()`
  workspace rows on 2026-12-27. Stage 5 (#10) filled the semidefinite,
  LP and binary-constraint rows and the binary count and `time_limit`
  limits on 2026-12-27. Stage 6 (#11) filled the standard QP test set
  row and added the edge cases on 2026-12-27. The fix for #31 (D23)
  added the small-costs row and the scaling and KKT-check limits on
  2026-12-27. Stage 7 (#12) added `alloc-failure` and `mutation`, the
  row of zuqp's plain C tested without R, a model's failed allocations,
  and the gap #35 and gap #38 rows on 2026-12-27. The fix for #35 and
  #37 (D18 as amended) filled the gap #35 row, added the gap #40 row and
  the re-solve and exact-regularisation limits, and added the binary
  group to the plain-C row on 2026-12-28. The leaf's check at `1e-8`
  (zuqp#40, D18 amended again) added its limit row and the sweep's two
  inaccurate leaves on 2026-12-28; the wrong-binary half of #40 stays a
  gap. The fix for #38 filled the gap #38 row on 2026-12-28. The fix
  for #42 (D23 amended, the tolerance) added certified optima to the
  small-costs row and its limit row on 2026-12-28. The fix for #47 (D23
  amended, Diagonal) added its oracle to the small-costs row and its
  limit row on 2026-12-28. The fix for #50 and #52 (D23 amended,
  Proximal) added certified optima and enumeration over certified
  leaves to the small-costs row, `zqp_form_prox()` to the plain-C row
  and its limit row on 2026-12-28. The one-flip check (zuqp#40, D18
  amended a third time) filled the gap #40 row, added its limit row, the
  leaves one flip away to the failed-allocation row and the `flips`
  group to the plain-C row on 2026-12-28.

## Kinds

`compiled` `spec` `lifecycle`

## Required checks

`Where` names the workflow file under `.github/workflows/` that runs the
check. Add `(own)` when that workflow is the package's own rather than a
call to r-actions.

| Check         | Status  | Where              |
| ------------- | ------- | ------------------ |
| sanitizers    | done    | native-checks.yaml |
| valgrind      | done    | native-checks.yaml |
| rchk          | done    | native-checks.yaml |
| gctorture     | done    | gctorture.yaml     |
| analyzers     | done    | native-checks.yaml |
| alloc-failure | done    | alloc-failure.yaml |
| mutation      | done    | mutation.yaml      |

## Boundaries

One row per boundary the package crosses. An oracle knows the answer:

- a conformance suite or test vectors;
- a reference implementation;
- a round trip;
- equivalent inputs compared;
- the bytes the other side received.

"No crash" is not an oracle.

<!-- markdownlint-disable MD013 -->
| Boundary | Oracle | Carried by |
| -------- | ------ | ---------- |
| vendored DAQP build | the release archive plus exactly the listed patches (none), byte for byte, and R's own table of the symbols CRAN refuses; DAQP's documented example (analytic solution) and generated problems with a known solution, multipliers and value, solved from C without R on Linux, macOS and Windows; the timer's `TIMELIMIT` | `tools/verify-vendor` (vendor.yaml); `ctest/daqp-test.c` (platforms.yaml); `test-vendor.R`, `test-symbols.R`, `test-info.R` |
| one-shot solutions (`qp_solve()`) | `quadprog::solve.QP()` on random strictly convex problems; the known-solution generator ported from DAQP's Julia tests; scaled KKT residuals of every solution | `test-oracle-quadprog.R`; `test-generated.R`; `helper-kkt.R` (`solve_checked()`) |
| duals and active set | analytic KKT points, one per kind of active constraint; the KKT system solved by base R for eliminated equalities; the stationarity identity; the snap against DAQP's own unsnapped point | `test-duals.R` |
| exit flags to statuses | DAQP's `constants.h` at the pin and the design's table, one real solve per flag DAQP can be made to return, made-up outcomes through a test-only C entry point for the rest and the `unknown` fallback | `test-status.R` |
| settings | `daqp_default_settings()` read through C at the pin; `DAQPSettings` in `types.h`; the struct C fills, read back | `test-settings.R` |
| problem mapping (R to DAQP) | design §6's table, read on DAQP's side through a test-only C entry point; analytic solutions per row | `test-mapping.R` |
| inputs (`Matrix`, integer, recycled, shaped) | equivalent inputs compared with the double base-matrix input; `solve.QP()` on `nearPD()`'s result; a hostile session | `test-input.R` |
| `zqp_prepare()`'s fast path (#33) | the checked path on the same arguments, bit for bit, over every kind of input (integer, named, `Matrix`, data frame, NA, NaN, ±Inf, ±1e30, crossed sides, a near-symmetric `H`, wrong shapes), one argument and two at a time; the fast path never signals; straddles at 1e30, 5,000 variables and -0; the checked path mocked to an error, for plain inputs | `test-prepare.R`; `helper-prepare.R` (`prepare_verdict()`, `prepare_cases()`) |
| refusals | the design's list of invalid inputs (§6, §10), each with its class | `test-validate.R`; `test-conditions.R` |
| quadprog interface (`qp_solve_quadprog()`) | `solve.QP()` on the same arguments: its result's names, types and lengths; solution, value, unconstrained solution, `Lagrangian` (equalities up to sign) and `iact` on random problems and `?solve.QP`'s example; stopping on exactly the problems it calls inconsistent; the KKT conditions of quadprog's own problem from the arguments alone; `factorized = TRUE` against `solve.QP(J, factorized = TRUE)` on the same factor, its upper triangle read as quadprog reads it; the differences design §5 lists, each against what `solve.QP()` does | `test-quadprog.R`; `helper-quadprog.R` (`quadprog_kkt()`, tested in `test-helpers.R`) |
| warm-started models (`qp_model()`, `qp_update()`, `qp_solve_model()`) | a cold `qp_solve()` of the same problem after every update, of each kind and of all at once: `x`, value and multipliers to 1e-8 and the status, with the scaled KKT residuals of the warm solve; `qp_solve()`'s result for the first solve, its names and its refusals, class and message | `test-model.R`; `test-model-state.R`; `helper-model.R` (`warm_cold_diff()`, `random_update()`, tested in `test-helpers.R`) |
| semidefinite problems and LPs | zuactglm's brute-force inner-problem oracle (ported, MIT, the same author) on its five cases in the split form at three scales, coefficients to 1e-9 and the zero and bound patterns exactly with polish; QPs built from their KKT conditions with a known optimum; LPs with published optima (Wyndor Glass, Chvátal, Klee–Minty) and random LPs against vertex enumeration; analytic KKT points for polish's made-up outcomes, kept and refused; `eps_prox`'s three meanings by hand; warm against cold for an LP model | `test-semidefinite.R`; `helper-semidefinite.R` (`inner_oracle()`, `lp_vertex_optimum()`, `psd_known_qp()`, tested in `test-helpers.R`) |
| binary constraints | enumeration of every assignment of the binaries, each leaf solved by `solve.QP()`, by vertex enumeration for an LP, or by `qp_solve()` with its KKT residuals checked for a singular `H`, on random MIQPs, binary rows and MILPs; the knapsack P01's published optimum and every subset of its items; a model after updates of the sides against enumeration and the cold solve; the `{0, 1}` default against the same problem with the bounds written; DAQP's sense read back for the mapping; made-up outcomes for D16, D18 and the binary snap | `test-binary.R`; `test-mapping.R`; `helper-binary.R` (`enumerate_binaries()`, `random_miqp()`, `binary_diff()`, tested in `test-helpers.R`) |
| standard QP test set | Maros–Mészáros: `00README.QP`'s OPT column to 1e-6 × max(1, abs(OPT)), 0 for HS268 and S268, with the scaled KKT residuals of every solution. CRAN tier: 26 CUTE-origin problems decoded from their SIF files, plus QPTEST. The decoder's model is checked against CUTEst's values at a second point and the README's dimensions, and clarabel must reach OPT before the fixture is written. CI tier: the 72 dense problems of qpbenchmark, converted in the job, with an expected-failure list whose entries must keep failing | `test-maros-meszaros.R`, `helper-maros-meszaros.R` (`mm_diff()` and `under_gctorture()`, tested in `test-helpers.R`); `maros-meszaros.yaml` (`tools/maros-meszaros/ci-tier.R`); `tools/maros-meszaros/make-fixture` |
| zuqp's plain C without R (`src/zqp_run.c`, `zqp_scale.c`, `zqp_polish.c`, `zqp_model_run.c`) | generated problems with a known solution, multipliers and active set, and `daqp_quadprog()` on the same problem bit for bit; refused setups' outcomes; `n_prox` of the problem DAQP solved, one per variable of an LP; scaling's exponent against `frexp()` and `ldexp()` at its threshold and cap; relative stationarity and polish on outcomes worked out by hand (kept, each refusal, the rank tolerance either side, row swaps); `zqp_form_prox()` a bit either side of `ZQP_PROX_RATIO`, with the bounds, the caller's `eps_prox` and the leaf's own; `zqp_kkt_passes()` a part in 1e6 either side of `ZQP_KKT_TOL`, and of `ZQP_BNB_TOL` for a leaf; a model's warm solves against cold ones after each kind of update, its warm start after `H` and `f` doubled in at most one iteration, a refused setup redone, and each of its allocations failed in turn; exact regularisation, the re-solve's leaf and its gap at `ZQP_BNB_TOL` worked out by hand, a leaf solved through DAQP, and a model the re-solve ran on bit for bit as its twin; `zqp_daqp_allocated()` on workspaces DAQP set up, each array it checks set to NULL in turn, and the drop hook through a solve and a model (zuqp#38); the one-flip check's bound, tolerance and comparison by hand, the flipped leaf's `eta_prox` and `eps_prox`, and the leaves solved in one workspace against `zqp_run_once()` of each, `eps_prox` changing between them, and its setup's `v` lost (zuqp#40); every oracle moved by `--perturb` must fail every group. Mutation-tested under AddressSanitizer | `ctest/zqp-test.c` (platforms.yaml, and mutation.yaml's suite) |
| binary constraints with a singular `H` and small costs (D18 as amended, zuqp#35, zuqp#37) | Klee–Minty with `x1` binary under three `H`, at cost scales 1 to 1e-7 and `b3` up to 1e7, boxed or not, against its leaves worked out by hand (their KKT conditions checked in `test-helpers.R`): never a wrong success, no bound or row violated; indicators with no curvature at four scales against enumeration with `solve.QP()` leaves; made-up outcomes of a known gap, a failed re-solve and a binary row; two MIQPs of the expert's sweep whose re-solved leaf was off (zuqp#40), against their enumerated optima, HiGHS leaves hard-coded and checked by an enumeration of active sets that uses no solver; a model updated to a flagged case, warm as cold; the problem DAQP receives under exact regularisation, its `fval_bound` and model updates of `f`, the sides and `H` against enumeration and the cold solve | `test-binary-check.R`; `helper-binary.R` (`km_binary()`, `km_leaf()`, `indicator_miqp()`, `indicator_leaf()`, `wrong_success()`, tested in `test-helpers.R`); `ctest/zqp-test.c` (`binary`) |
| a branch and bound's choice of binary with a singular `H` (the leaf right, the binary wrong; D18 amended a third time, zuqp#40) | the Klee–Minty case that was a wrong success, against its leaves worked out by hand; the expert's sweep's case 238 hard-coded to 17 digits, against enumeration over leaves certified in base R (`certified_leaf()`); made-up incumbents on leaves whose values and multipliers are worked out by hand, QP and LP: certified with nothing solved, a flip solved and not better, a better leaf that certifies itself, one that does not, one binary; the bound in the caller's units at costs times 1e-6; sides `{-1, 2}`, where the step is not the sum of the sides, against the bound by hand (zuqp#71); a binary row second of two with sides `{-1, 2}`, its raw gap, flips and better against values by hand, and a solve against enumeration (zuqp#73); a model across the check, warm as cold; the leaves' bound, tolerance, comparison, flipped leaf and shared-workspace solves by hand in C, against `zqp_run_once()` of each leaf, with sides `{-1, 2}`, leaves of unequal terms, the tolerance at `f_exp > 0`, the binary row second of two and exact regularisation at `f_exp > 0` (zuqp#71 to zuqp#73) | `test-binary-flips.R`; `test-binary-check.R` (the Klee–Minty grid); `ctest/zqp-test.c` (`flips`) |
| DAQP under a failed allocation (zuqp#38) | each of DAQP's allocations failed in turn, in a forked child, over nine cases solved by hand (one-shot QPs positive definite, with an eliminated equality and semidefinite, an LP, two MIQPs, an MILP, a model through two updates, and an MIQP leaf's two neighbours in one workspace, zuqp#40): every run refused, without success, right or a crash in setup, never a wrong success; the clean run of each right; and `--perturb` moves every solution and must fail. The class of the error on every path (one-shot, `qp_solve_quadprog()`, a branch and bound's re-solve, a made-up incumbent's leaves one flip away for a QP and an LP, `qp_model()`, an update and a solve that set a model up again), with a test hook that drops `work->v` after the k-th setup, and the solve after it right | `ctest/alloc-test.c` (`ctest/hook.h`, platforms.yaml; on Windows, which has no `fork()`, only the clean runs); `ctest/zqp-test.c` (`alloc`); `test-conditions.R`: a workspace DAQP could not allocate is a zuqp_alloc_error, on every path; `test-model-state.R` |
| edge cases (design §14) | analytic answers (vertices, clamped minimisers, KKT systems solved by base R, subsets of a knapsack weighed), `solve.QP()` on the same problems, and enumeration of the binaries | `test-edge.R` |
| small costs (D23, zuqp#31) | Klee–Minty cubes (n = 3, 5, 7) and Chvátal's example at scales 1 to 1e-300, against optima, signed duals and values worked out by hand, with KKT residuals in the problem's own units; the suite's LPs at `2^-k` times unit costs against the unit-cost solve, to the bit; LPs with a planted unique optimum (the expert's sweep, cut); a model updated to small costs with another optimum, by hand; the knapsack against enumeration of its subsets, with `fval_bound` and `abs_subopt`; polish at small scale; a semidefinite QP the check flags, and made-up outcomes of a known `rho`; for a QP's tolerance (zuqp#42), three semidefinite QPs of the expert's sweep at costs times 1e-6, wrong successes before, against optima certified by the KKT system of their active sets with no solver (checked again in `test-helpers.R`), the `eta` DAQP receives worked out by hand, a positive definite QP to the bit whatever `eta` is, a model's `eta` after updates against the cold problem's and its solve warm as cold, and a re-solved leaf against Klee–Minty's leaf by hand; for an `H` DAQP would take as diagonal (zuqp#47), the 2x2 repro against its closed form and its duals against stationarity, tiny `H` and `f` of hscale.R's families against the KKT conditions of the problem at scale 1, a model in and out of the scaling warm as cold, and two branch and bounds against enumeration by hand, one through exact regularisation and the re-solved leaf; for a boxed QP whose costs dwarf `H` (zuqp#50, zuqp#52), hscale.R's `pd_H` family at three scales against optima certified by the KKT system of their active sets in base R, from a guess never trusted, boxed MIQPs against enumeration over such certified leaves, the `eps_prox` DAQP receives worked out by hand, a model walked across the rule warm as cold and on the cold path, and a sample of the suite's families below the rule given the caller's `eps_prox` | `test-small-costs.R`; `test-diagonal-h.R`; `test-tiny-h.R`; `helper-small-costs.R` (`klee_minty()`, `chvatal()`, `wyndor()`, `planted_lp()`, `small_cost_diff()`, `s1_small_cost_cases()`, `active_set_certificate()`, `certified_diff()`, `kkt_certified()`, `certified_leaf()`, tested in `test-helpers.R`); `ctest/zqp-test.c` (`scale`) |
<!-- markdownlint-enable MD013 -->

## Objects

One row per object that outlives the call that made it. "Sequences" is
the test of its out-of-order use (abort then read, use after end, use
after free). The guard columns name the test, or say why the guard
cannot apply.

<!-- markdownlint-disable MD013 -->
| Object | Sequences | Fork | Unwind | Owner |
| ------ | --------- | ---- | ------ | ----- |
| `qp_model()` workspace | `test-model-state.R`: each sequence against its documented terminal state, the cold solve of the problem the model holds: after each of a model's allocations failed in turn (a test hook, `zqp_model_fail_alloc()`; `ctest/zqp-test.c` too), after `infeasible`, an iteration limit, an update DAQP refuses (D19) and one it refuses at setup, a refused equality change, `H` on an LP model, an update of a model made with `f = NULL`, a refusal of dimensions or values; a model restored by `readRDS()` and a forged one (`zuqp_invalid_model`); copies sharing the workspace | `test-model-state.R`: a forked child's updates and solves leave the parent's model as it was (fork); not on Windows, which has no `fork()`, nor under valgrind, where a forked child's exit reports the parent's thread state as lost | `test-model-state.R`: an R error inside qp_update() leaves the model as it was (unwind) | `test-model-state.R`: a model is freed once, when its last copy is collected (owner), counted in C, and under valgrind and AddressSanitizer in the full profile; a model whose allocation failed is freed once by its finalizer, and one whose first allocation failed is never counted |
<!-- markdownlint-enable MD013 -->

## Limits

One row per limit the package enforces. "Straddled by" is the test of
`limit - 1`, `limit` and `limit + 1` on every path that reaches it.

<!-- markdownlint-disable MD013 -->
| Limit | Unit | Straddled by |
| ----- | ---- | ------------ |
| finite bound magnitude | `DAQP_INF`, `1e30`, on `lower`, `upper`, `bl` and `bu` at both signs | `test-limits.R`: a finite side below 1e30 is taken, at 1e30 or above refused |
| symmetry of `H` | `max(abs(H - t(H)))` over `max(abs(H))`, `1e-10`, at three scales | `test-limits.R`: H is symmetric enough up to 1e-10 |
| large-problem warning | variables, 5000, from `zqp_prepare()`, `qp_solve()`, `qp_solve_quadprog()` and `qp_model()` | `test-limits.R`: zuqp_large_problem is warned above 5000; qp_solve_quadprog() warns above 5000; `test-model-state.R`: qp_model() warns above 5000 variables and refuses past 46339, as qp_solve() |
| dimensions | variables, 46339; `n * nrow(A)` and `n + nrow(A)`, `INT_MAX` (zuqp#26), in R and in C (C's through compact sequences with a dim attribute, at `2^31 - 2` and `2^31` entries and at `INT_MAX` and `INT_MAX + 1` constraints; `INT_MAX` entries only with `n = 1`, as it is prime, where the constraints are past it, zuqp#75), and on `Amat` for `qp_solve_quadprog()`; variables for `qp_model()` | `test-limits.R`: n is at most 46339, A's entries and the constraints, qp_solve_quadprog() refuses n past 46339, qp_solve_quadprog() limits Amat's entries; `test-conditions.R`: C refuses n past 46339, C refuses A's entries and the constraints past INT_MAX itself; `test-model-state.R`: qp_model() warns above 5000 variables and refuses past 46339, as qp_solve() |
| `iter_limit` | iterations, a solve's own count `k` (stops at `k - 1` and `k`, solves at `k + 1`) | `test-limits.R`: iter_limit stops a solve at its own count |
| `meq` | equality columns of `Amat`, `0` to `q` (`-1`, `0`, …, `q`, `q + 1`; `NA`, `Inf`, `2^31`, a fraction) | `test-quadprog.R`: meq takes 0 to q, and q + 1 is refused |
| binary constraints | bounds and rows named together, `n` (`n - 1`, `n`, `n + 1` by every mix of `binary` and `binary_rows`, as indices and logical vectors), in `qp_solve()`, `qp_model()` and C | `test-limits.R`: binary bounds and rows are at most n together; `test-conditions.R`: C refuses problems R would never pass |
| `time_limit` | seconds, `0` meaning none; read every 32 iterations, and every 32 nodes in a branch and bound | `test-limits.R`: time_limit stops a branch and bound with its incumbent (`feasible`) and without one (`time_limit`), each at node 32 of a longer tree; `test-status.R`: time_limit stops a solve |
| `iter_limit` in a branch and bound | iterations per relaxation, not of the tree | `test-limits.R`: iter_limit bounds each relaxation (3 solves a tree of 11 iterations, 2 stops its root) |
| polish's tolerances | a multiplier's sign, `1e-9` times the gradient's scale; a pivot, `1e-12` of the first, each at the limit and `1e-6` of it either side | `test-semidefinite.R`: polish's sign and rank tolerances hold at their limits |
| cost scaling (D23) | `max(abs(f))` of an LP, scaled below 1 (`1 - 2^-53` scaled, 1 and `1 + 2^-52` not, a QP never); the exponent, at most 1023 (`2^-1022`, `2^-1023` to [1, 2), `2^-1024` and `2^-1074` capped) | `test-small-costs.R`: an LP's costs are scaled when they are all below 1, and only then; an LP with no costs, and one with subnormal costs, are handled |
| KKT check (D23) | `rho`, relative stationarity, `1e-4` (`1e-4`, and a part in `1e6` either side), only for flag 1 with `n_prox > 0` and no binaries | `test-small-costs.R`: the check's threshold is 1e-4, relative to the problem's terms |
| a QP's relative `eta` (D23 amended, zuqp#42) | `max(abs(f))` of a QP with the automatic `eta_prox`, below 1 (`1 - 2^-53` relative, 1 and `1 + 2^-52` DAQP's own, `f = 0` and an LP untouched); the floor `1e-10 * max(abs(diag(H))) * max(1, b)`, `b` the largest finite bound, at costs of 1e-300, with bounds, without and below 1, and at 1 or more DAQP's own, read from the diagonal (`diag(1, 100)`, and the largest entry off it, one-shot and in a model, zuqp#74); a set `eta_prox` and `dual_tol` either side of DAQP's default | `test-small-costs.R`: a QP's eta is relative to its costs below 1, and DAQP's own from 1; eta has a floor from H and the bounds, so that tiny costs stop; eta's floor reads H's diagonal, one-shot and in a model; an eta_prox the caller set stands, and dual_tol tightens eta as in DAQP; `ctest/zqp-test.c` (`scale`) |
| a QP's `H` scaled when DAQP would take it as diagonal (D23 amended, zuqp#47) | off-diagonal entries at `zero_tol` (either sign), a part in 2^52 above it and all 0; `zero_tol` set to 1e-12 either side; the larger of `max(abs(H))` and `max(abs(f))` at `1 - 2^-53` and 1, `max(abs(f))` bounding `k`; `k` capped at 1023 | `test-diagonal-h.R`: H is scaled only when its off-diagonal entries are within zero_tol; `ctest/zqp-test.c` (`scale`) |
| a boxed QP's `eps_prox` made positive (D23 amended, zuqp#50, zuqp#52) | `kappa = max(abs(f)) / (max(abs(diag(H))) * max(1, b))`, `1e7` (at it and a bit either side, with bounds of 10 and 0.5 and a negative cost), only with every variable boxed (one infinite bound, not), binaries included, and an automatic `eps_prox` (1e-5 and 0 set stand, -1e-4 becomes 1e-4); `max(abs(diag(H)))` read from the diagonal (`diag(1, 100)` at `kappa` 1e7 and a bit above, one-shot and in a model, zuqp#74) | `test-tiny-h.R`: DAQP is given a positive eps_prox only for a boxed QP above kappa 1e7; kappa reads H's diagonal, one-shot and in a model; `ctest/zqp-test.c` (`scale`, `binary`) |
| re-solved leaf's KKT check (D18 amended again, zuqp#40) | `rho` of the re-solved leaf, `1e-8` (`1e-8`, and a part in `1e6` either side; NaN fails), only when the leaf took the proximal path | `ctest/zqp-test.c` (`stationarity`): the check's two thresholds; `test-binary-check.R`: a re-solved leaf less stationary than 1e-8 is no success |
| one-flip check (D18 amended a third time, zuqp#40) | the leaf's bound, the sum of the positive `lam_i step_i` in the caller's units, against `ZQP_BNB_TOL` of the objective's terms plus `abs_subopt` and `rel_subopt` times the value (by hand, with them and without, and with sides `{-1, 2}`, zuqp#71); a leaf one flip away better by more than `ZQP_BNB_TOL` of the larger terms (a part in `1e6` either side, with the larger terms each leaf's in turn and at `f_exp > 0`, zuqp#72; NaN never better) | `ctest/zqp-test.c` (`flips`); `test-binary-flips.R`: the leaf's bound is in the caller's units, at any scale; the leaf's bound reads each binary's step, with sides {-1, 2} |
| re-solve check (D18 as amended) | the gap, the incumbent's objective less its leaf's over the larger of their terms, `1e-8` (a part in `1e6` either side), only for flag 1 or 4 with `n_prox > 0` and binaries | `test-binary-check.R`: the incumbent's leaf is re-solved, and its point reported; `ctest/zqp-test.c`: past and below `ZQP_BNB_TOL` by a part in 1e6 |
| one-flip check's leaves (D18 amended, zuqp#57) | a leaf that passes D23's own check and is worse than the incumbent by more than `ZQP_KKT_TOL` of its terms plus the caller's suboptimality is no better (a part in `1e6` either side; NaN, and within the suboptimality, not worse); any other unsolved or failed leaf leaves the incumbent uncertified | `ctest/zqp-test.c` (`flips`); `test-binary-flips.R`: a leaf one flip away that DAQP could not solve leaves the incumbent uncertified; S1 case 57 stays a success: a far worse leaf is no better, checked or not |
| re-solve gap's floor (D18 amended, zuqp#69) | `sum abs(f_j) * min(1, max(abs(l_j), abs(u_j)))` over variables with two finite bounds (a bound below 1, and one variable unboxed, by hand) | `ctest/zqp-test.c` (`binary`); `test-binary-check.R`: an optimum at the origin is certified, whatever the re-solve's rounding |
| `unconstrained.solution`'s definiteness (zuqp#64) | the smallest pivot of `chol(Dmat)`, squared, over `max(diag(Dmat))`, `1e-12` (a part in `1e6` either side); `chol()`'s refusal matched in English and Russian | `test-quadprog.R`: unconstrained.solution is NA for a Dmat that is singular to rounding |
| `fval_bound` (zuqp#59) | the caller's objective at the point reported against the bound: at it, an ulp above (kept) and an ulp below (`infeasible`, `x` `NA`); `Inf` and `1e30` no bound | `test-fval-bound.R`: fval_bound is the caller's objective, at the optimum and a bit either side (one-shot PD, `J* = 0`, LP, semidefinite, binary, model); the default fval_bound bounds nothing, at any scale |
| primal feasibility of a success (zuqp#60) | the largest violation over `max(1, finite sides, row values)`, `primal_tol` | `test-tiny-h.R`: a success meets its bounds and rows, and a forced proximal path is polished |
| polish's sign test (zuqp#66) | a multiplier's wrong sign, `1e-9` of the largest term the gradient sums, unfloored (at it, a part in `1e6` either side, at scales `1e-16` and `1e6`) | `test-semidefinite.R`: polish's sign test is relative to the gradient's terms, unfloored; `ctest/zqp-test.c` (`polish`) |
| an LP's per-variable check (zuqp#67) | each variable's `abs(g_j)` over its own terms, floored at `1e-11` of the largest (a part in `1e6` either side of `ZQP_KKT_TOL` through the floor) | `ctest/zqp-test.c` (`stationarity`); `test-small-costs.R`: an LP's check is per variable |
| positive semidefinite `H` on the proximal path (zuqp#63) | the pivoted Cholesky's tolerance, `1e-10` of `max(abs(H))` (a negative pivot a part in `1e6` within, kept; `1e-3` past, `zuqp_setup_error`), one-shot and model | `test-semidefinite.R`: an indefinite H on the proximal path is a setup error |
| exact regularisation's cap (zuqp#68) | `delta_j` at most `2^26 abs(f_j) / abs((l_j + u_j) / 2)`, none below `1e-8`, one-shot only; a model is not capped (recorded limit, design §11) | `test-binary-check.R`: exact regularisation keeps a binary's cost at extreme scales |
| exact regularisation | a binary's row and column of `H`, all exactly 0 (0, and `1e-300` on the diagonal or 0.5 off it, not) | `test-binary-check.R`: exact regularisation is what DAQP receives, and only for binaries with no curvature; `ctest/zqp-test.c`: a binary coupled through `H` is not regularised |
<!-- markdownlint-enable MD013 -->
