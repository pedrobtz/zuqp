# zuqp: roadmap

Status: draft 2026-12-26. Implements [design.md](design.md).
Target: v0.1.0, first on r-universe; CRAN submission is decided later.
Tracking: [v0.1.0 (#4)](https://github.com/pedrobtz/zuqp/issues/4), with one
sub-issue per stage.

The design's proposal (its old §18) put vendoring in Stage 0 and had no
assurance, Full CI or review stages. This plan keeps its order of features,
moves vendoring into a stage of its own after the package identity, and
adds the closing stages every package in the portfolio has.

## Stages

| Stage | Title | Size | CI | Issue | Pull request | Done |
| --- | --- | --- | --- | --- | --- | --- |
| 0 | [Package identity](#stage-0--package-identity) | S | quick | [#5](https://github.com/pedrobtz/zuqp/issues/5) | [#23](https://github.com/pedrobtz/zuqp/pull/23) | 2026-12-26 |
| 1 | [Vendored DAQP](#stage-1--vendored-daqp) | M | full | [#6](https://github.com/pedrobtz/zuqp/issues/6) | | |
| 2 | [One-shot solves](#stage-2--one-shot-solves) | L | full | [#7](https://github.com/pedrobtz/zuqp/issues/7) | | |
| 3 | [The quadprog front end](#stage-3--the-quadprog-front-end) | S | quick | [#8](https://github.com/pedrobtz/zuqp/issues/8) | | |
| 4 | [Models and warm starts](#stage-4--models-and-warm-starts) | M | full | [#9](https://github.com/pedrobtz/zuqp/issues/9) | | |
| 5 | [Semidefinite problems and binary constraints](#stage-5--semidefinite-problems-and-binary-constraints) | M | quick | [#10](https://github.com/pedrobtz/zuqp/issues/10) | | |
| 6 | [Test sets, edge cases and benchmarks](#stage-6--test-sets-edge-cases-and-benchmarks) | M | quick | [#11](https://github.com/pedrobtz/zuqp/issues/11) | | |
| 7 | [Assurance](#stage-7--assurance) | M | quick | [#12](https://github.com/pedrobtz/zuqp/issues/12) | | |
| 8 | [Full CI](#stage-8--full-ci) | M | full | [#13](https://github.com/pedrobtz/zuqp/issues/13) | | |
| 9 | [v0.1.0 readiness](#stage-9--v010-readiness) | S | full | [#14](https://github.com/pedrobtz/zuqp/issues/14) | | |
| 10 | [Review](#stage-10--review) | M | full | [#15](https://github.com/pedrobtz/zuqp/issues/15) | | |

Sizes: S is a day or less, M a few days, L the most a single review can
take.

## Stage 0 — Package identity

**Issue.** [#5](https://github.com/pedrobtz/zuqp/issues/5), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. The only C is routine registration.

**Goal.** The package says what it is, builds its one stub C file with
hidden symbols, and runs the portfolio's r-actions CI at the quick profile
in under five minutes.

**Work.**

- `DESCRIPTION`: real `Title` and `Description` naming DAQP (D15),
  `Authors@R` with `aut`, `cre` and `cph`, `Depends: R (>= 4.1)`,
  `Language: en-GB`, `URL` and `BugReports`, `Version: 0.0.0.9000`,
  `Suggests` as design §13 lists, with knitr and rmarkdown kept.
- `.Rbuildignore` with every entry the shared `r-package.md` rules list.
- CI callers copied from r-actions `examples/` and pinned to `@v1`,
  replacing the scaffold's: `R-CMD-check.yml` (with the
  `{"os": "windows-latest", "r": "devel"}` runner row), `assurance.yml`
  (`ungated-jobs: fail`), `coverage.yml` (`native: true`),
  `native-checks.yml`, `gctorture.yml` (daily `cron` while the roadmap is
  implemented), `pkgdown.yml`. A free weekly slot between Saturday 00:00
  and Monday 06:00 UTC, recorded in `CLAUDE.md`.
- The labels `full-ci`, `ci:minimal` and `ci:docs`.
- `src/zuqp.c`: `R_init_zuqp` registering routines, with
  `R_useDynamicSymbols(dll, FALSE)` and `R_forceSymbols(dll, TRUE)`;
  `src/Makevars` and `Makevars.win` with `PKG_CFLAGS = $(C_VISIBILITY)`
  (design §3, R3).
- The test runner: the suite shuffled, run from a file that prints its
  seed, with coverage on.
- `.agents/assurance.md` checked by `assurance.yml`.

**Tests.**

- Exported symbols: `nm` of the built shared object lists `R_init_zuqp`
  and nothing else of zuqp's, in `tests/testthat/test-symbols.R`.
- Test order: the suite passes under the runner's printed seed, which the
  CI log shows.

**Exit criteria.**

- `R CMD check` passes on the quick r-actions profile, and every check on
  the pull request finishes in under five minutes.
- `assurance.yml` passes with `ungated-jobs: fail`.
- The symbol test exists and was seen to fail (with the visibility flag
  removed).

**Design.** [§3](design.md#3-position-in-the-zu-family) and
[§13](design.md#13-build-portability-and-cran).

**Done.** 2026-12-26. The callers keep the scaffold's `.yaml` names
(`R-CMD-check.yaml` and so on), which the README's badges and the sibling
packages use. The weekly slot is Saturday 17:00–18:00 UTC.
`native-checks.yaml` has no `sanitizers` job yet: r-actions' verifier
requires a `__ubsan` symbol, which `R_init_zuqp` alone does not produce
(r-actions#68), so Stage 1 adds it with DAQP's C. The R-devel Linux legs
take the Suggests as binaries (`.github/ci-binaries.R`), because clang23's
flang cannot build quadprog (r-actions#157).

## Stage 1 — Vendored DAQP

**Issue.** [#6](https://github.com/pedrobtz/zuqp/issues/6), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full — a vendored library is added: sanitizers, valgrind, rchk and
every platform leg build DAQP for the first time`.

**Goal.** DAQP at a pinned release compiles inside zuqp on every leg,
CRAN-clean, is verified against upstream, and solves known problems from C
without R.

**Work.**

- `tools/vendor-daqp` fetches the pinned release (open question 5) into
  `src/vendor/daqp/{src,include}/` with upstream's `LICENSE` there;
  `src/vendor/PROVENANCE` records tag, commit, archive and per-file
  SHA-256, and the patches; `tools/verify-vendor` checks "upstream plus
  exactly these patches"; patches, if any, in `tools/patches/`.
- `src/Makevars(.win)`: `-DPROFILING`, the vendor include path, the
  object list; `src/zqp_daqp.h` as the one file that includes DAQP's
  headers, with `utils.h` (which pulls in `<windows.h>` under
  `PROFILING`) kept out of files that include R's headers.
- `zuqp_info()` (design §5): zuqp's version, DAQP's release, commit and
  patches, from a generated `R/daqp-version.R`.
- `ctest/`: a C program that builds DAQP as zuqp compiles it, without R,
  and solves DAQP's documented example and generated problems with a
  known solution; run per OS through `platforms.yml` and
  `tools/ci/platform.sh`. Later stages and the `mutation` check reuse it.
- The `sanitizers` job in `native-checks.yaml`, deferred from Stage 0
  (r-actions#68), copied from r-actions' `examples/native-checks.yml`.
- `vendor.yml` and `vendor-upstream.yml` callers; `inst/COPYRIGHTS` and
  `Authors@R` entries for DAQP's authors.
- Record in the design what the stage measured: warnings under CRAN's gcc
  and clang flags, the Rtools build, `clock_gettime` under `-std=c99` on
  glibc, and open question 5's amendments as decided.

**Tests.**

- Vendored tree: `tools/verify-vendor` against the release archive and
  `PROVENANCE`'s hashes, in `vendor.yml`.
- Forbidden symbols: `nm -u` of every object, failing on stdio, `abort`,
  `exit` and the system RNG, in `vendor.yml` and `test-symbols.R`.
- `zuqp_info()`: equals `PROVENANCE`'s tag, commit and patches, in
  `tests/testthat/test-info.R`.
- DAQP as built: the documented example's published solution, and
  generated problems' known solutions (a port of DAQP's MIT-licensed
  Julia `generate_test_QP`), in `ctest/`, on Linux, macOS and Windows.
- Timer: a tiny `time_limit` on a large problem returns `TIMELIMIT` with a
  non-zero solve time, in `ctest/`, on each OS (design §19, criterion 4).

**Exit criteria.**

- A full-profile run is green on the pull request, with no compiler
  warning from DAQP's files on any leg.
- `vendor.yml` and the `ctest/` step of `platforms.yml` are green.
- Every test above exists and was seen to fail (a hash changed, a symbol
  added, a solution perturbed).

**Design.** [§4](design.md#4-architecture),
[§9](design.md#9-the-vendored-library-as-zuqp-uses-it) and
[§13](design.md#13-build-portability-and-cran).

## Stage 2 — One-shot solves

**Issue.** [#7](https://github.com/pedrobtz/zuqp/issues/7), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full — the first C that builds R objects around DAQP's memory
(PROTECT, and the free order of §12), which every later stage reuses;
a dispatched step-100 gctorture run before merging`.

**Goal.** `qp_solve()` solves a convex QP with bounds, two-sided rows and
equalities and returns the `zuqp_result` of design §5, with every status
and refusal.

**Work.**

- `R/conditions.R`: `zuqp_error` and `zuqp_warning` roots and the
  classes of §10.
- `qp_settings()`: every `DAQPSettings` field at the pin, under DAQP's
  name and default; `time_limit = Inf` mapped to 0.
- `qp_solve()` without `binary`: validation (§6, §8, §10, open question
  8), packing in `src/zqp_pack.c` (row-major `A`, `ms = n`, `±DAQP_INF`,
  sense flags), the one-shot path of D14 with §12's ownership, and
  `src/zqp_result.c`: statuses for every flag and the `unknown` fallback,
  `success` (open question 4), `duals` and `active` (open question 2),
  `x` at active bounds (open question 6), `regularised`.
- `format()` and `print()` for `zuqp_result`.
- `zuqp_large_problem` above `n = 5000`.
- Test helpers: `helper-kkt.R` (scaled KKT residuals), `helper-generate.R`
  (the known-solution generator, with attribution), and random strictly
  convex problems with a known feasible point.
- The Get started article's first two sections evaluated.

**Tests.**

- Solutions: `quadprog::solve.QP()` on random strictly convex problems,
  `x` and `value` to 1e-8 relative, in `test-oracle-quadprog.R`.
- Known solutions: the generator's `x*`, to a tolerance scaled by the
  condition number, in `test-generated.R`.
- Optimality: scaled KKT residuals of every solution a test makes, in
  `helper-kkt.R`.
- Duals and `active`: analytic KKT points for a lower and an upper bound,
  a row on each side, an equality and an eliminated equality, in
  `test-duals.R`.
- Statuses: each flag DAQP can be made to return (optimal, infeasible
  from setup and from the solve, iteration limit, time limit), and an
  unknown code through a test-only C entry point, in `test-status.R`.
- §6 mapping rows: `±Inf`, a bound on one side only, `bl == bu`, in
  `test-mapping.R`.
- Refusals: wrong shapes, `NA` and `NaN`, `H` asymmetric past 1e-10
  relative, `bl > bu`, a finite bound at `1e30`, each with its class, in
  `test-validate.R`.
- Inputs and names (open question 8), in `test-input.R`.
- Settings: `qp_settings()` against `daqp_default_settings()` read
  through C at the pin, every field, in `test-settings.R`.
- Limits: symmetry at 1e-10 relative, the finite-bound cap at `1e30`, the
  warning at `n` 4999, 5000 and 5001, `iter_limit` at a solve's own count
  minus one, the count and plus one, in `test-limits.R`.

**Exit criteria.**

- A full-profile run is green on the pull request, and a dispatched
  step-100 gctorture run on its last commit.
- Every `**Tests.**` line exists, compares with its oracle, and was seen
  to fail.
- `.agents/assurance.md` rows for solutions, duals, statuses, settings
  and these limits filled.
- Open questions 2, 4, 6 and 8 decided, and the design says so.

**Design.** [§5](design.md#5-public-r-api-complete-v010-surface),
[§6](design.md#6-problem-mapping), [§8](design.md#8-numerical-policy),
[§10](design.md#10-errors), [§11](design.md#11-limits) and
[§12](design.md#12-memory-model).

## Stage 3 — The quadprog front end

**Issue.** [#8](https://github.com/pedrobtz/zuqp/issues/8), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. R only, on Stage 2's C.

**Goal.** `qp_solve_quadprog()` takes `solve.QP()`'s arguments and returns
its exact list shape, so migration is a rename.

**Work.**

- `qp_solve_quadprog(Dmat, dvec, Amat, bvec, meq = 0)`: columns as
  constraints, the first `meq` equalities, `bvec` the lower side; the
  result's `solution`, `value`, `unconstrained.solution`, `iterations`
  (`c(iterations, NA_integer_)`), `Lagrangian` and `iact` as open
  question 2 decides; `zuqp_infeasible` where `solve.QP()` stops.
- The Get started article's quadprog section evaluated.

**Tests.**

- Shape: names, types and lengths identical to `solve.QP()`'s on the same
  inputs, in `test-quadprog.R`.
- Values: `solution`, `value` and `unconstrained.solution` to 1e-8,
  `Lagrangian` (equalities up to sign), `iact` as a set, on random
  problems and on `?solve.QP`'s example, in `test-quadprog.R`.
- Infeasible: `zuqp_infeasible` exactly where `solve.QP()` reports
  inconsistent constraints, in `test-quadprog.R`.
- `meq`: 0, `q` and `q + 1` (refused), and inputs `solve.QP()` accepts,
  in `test-quadprog.R`.

**Exit criteria.**

- `R CMD check` passes on the quick profile.
- Every `**Tests.**` line exists, compares with `solve.QP()`, and was seen
  to fail.

**Design.** [§5](design.md#5-public-r-api-complete-v010-surface), D5.

## Stage 4 — Models and warm starts

**Issue.** [#9](https://github.com/pedrobtz/zuqp/issues/9), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full — an external pointer and its finalizer own DAQP's workspace
(§12); a dispatched step-100 gctorture run before merging`.

**Goal.** `qp_model()`, `qp_update()` and `qp_solve_model()` solve
sequences of nearby problems warm, with the model's state defined after
every sequence of calls.

**Work.**

- `src/zqp_model.c`: a workspace behind an external pointer with a
  finalizer, R vectors copied in, `qp.sense` aliasing `work.sense` (D12),
  `daqp_update_ldp()` with the mask of what changed (§7).
- The model object, `qp_update()`'s return, copies and restored models
  (open question 8); refusals checked before the workspace is touched:
  a changed equality status, changed dimensions, `H` on an LP model.
- `format()` and `print()` for the model.
- The Get started article's model section evaluated.

**Tests.**

- Warm equals cold: a model updated `k` times gives each cold
  `qp_solve()`'s `x` and status, for updates of `f`, bounds, `H` and `A`;
  iterations recorded, not asserted, in `test-model.R`.
- Sequences: solve after `infeasible`, after an iteration limit, after a
  refused update; update after a refused update; a refused equality
  change; a model restored by `readRDS()`; a copy sharing the workspace;
  each against its documented terminal state, in `test-model-state.R`.
- Guards: an R error inside `qp_update()` leaves the model as it was
  (unwind); a forked child's solve leaves the parent's model unchanged
  (fork); the finalizer frees once (owner, under the full profile's
  valgrind and ASan), in `test-model-state.R`.

**Exit criteria.**

- A full-profile run is green on the pull request, and a dispatched
  step-100 gctorture run on its last commit.
- The `Objects` row of `.agents/assurance.md` filled, every guard naming
  its test.
- Every `**Tests.**` line exists and was seen to fail.

**Design.** [§7](design.md#7-warm-starts-and-models) and
[§12](design.md#12-memory-model), D7 and D12.

## Stage 5 — Semidefinite problems and binary constraints

**Issue.** [#10](https://github.com/pedrobtz/zuqp/issues/10), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. It adds paths through C that Stage 2 and 4 built; the
full set sees them in Stage 8.

**Goal.** Semidefinite `H`, LPs (`H = NULL`) and binary constraints solve
as the design and open questions 3 and 6 decide, in one-shot solves and
in models.

**Work.**

- The LP and semidefinite paths, `regularised`, and `eps_prox`'s three
  meanings (§5, §8); the `polish` setting if open question 6 adopts it.
- `binary` (and `binary_rows`, if open question 3 adopts it) for
  `qp_solve()` and `qp_model()`, with zuqp's own checks (finite sides,
  the count limit) and the binary set fixed for a model's life.
- Branch-and-bound limits: `time_limit`, the pruning tolerances, and the
  `feasible` status.

**Tests.**

- Semidefinite accuracy: zuactglm's inner-problem cases in the split form
  against a port of its brute-force oracle (MIT, same author),
  coefficients to 1e-9 and the zero and bound pattern exactly, in
  `test-semidefinite.R`.
- LPs: small LPs with published optima, an unbounded LP, `regularised`
  `TRUE`, in `test-semidefinite.R`.
- Binary constraints: brute-force enumeration of the binaries on random
  MIQPs, a knapsack with a known optimum, binary rows, an MILP, and the
  same through a model after updates of the sides, in `test-binary.R`.
- Limits: the binary count at `n - 1`, `n` and `n + 1`; `time_limit`
  stopping a branch and bound with an incumbent (`feasible`) and without
  (`time_limit`), in `test-limits.R`.

**Exit criteria.**

- `R CMD check` passes on the quick profile.
- Every `**Tests.**` line exists, compares with its oracle, and was seen
  to fail.
- Open questions 3 and 6 decided, and the design says so.

**Design.** [§2](design.md#2-scope), [§6](design.md#6-problem-mapping),
[§8](design.md#8-numerical-policy) and [§11](design.md#11-limits).

## Stage 6 — Test sets, edge cases and benchmarks

**Issue.** [#11](https://github.com/pedrobtz/zuqp/issues/11), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. Tests and tools only; the larger test set runs in its own
gated workflow.

**Goal.** zuqp is measured against the standard QP test set and every
edge case of §14, and the §15 performance targets are measured and
recorded.

**Work.**

- Maros–Mészáros in the form open question 7 decides: a script under
  `tools/` that builds the fixture from a pinned upstream, the CRAN-sized
  fixture under `tests/testthat/fixtures/` with its provenance and
  notice, and the larger CI-only set in a gated workflow of zuqp's own,
  with an expected-failure list.
- Each §14 edge case as a permanent regression test.
- `tools/run-benchmarks` against `quadprog`, `osqp` and
  `ROI.plugin.qpoases`, with results recorded in the design (§15).

**Tests.**

- Maros–Mészáros, CRAN tier: objectives against `00README.QP`'s OPT
  column to 1e-6 × max(1, |f*|), and scaled KKT residuals, in
  `test-maros-meszaros.R`.
- Maros–Mészáros, CI tier: the same on the larger set, in its own
  workflow.
- Edge cases: each against an analytic answer or `solve.QP()`, in
  `test-edge.R`.
- Benchmarks: the §15 targets, measured and recorded (not asserted).

**Exit criteria.**

- `R CMD check` passes on the quick profile, with the CRAN test run
  under 15 seconds.
- The CI-tier workflow is green and gated as the shared `ci.md` rules
  require (`assurance.yml` reports no ungated job).
- Open question 7 decided, and the design says so.

**Design.** [§14](design.md#14-testing) and
[§15](design.md#15-performance-targets).

## Stage 7 — Assurance

**Issue.** [#12](https://github.com/pedrobtz/zuqp/issues/12), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`.

**Goal.** zuqp meets the shared `assurance.md` rules for the kinds it
declares, with no new feature.

**Work.**

- `alloc-failure.yml`, and `mutation.yml` over `ctest/` on a schedule.
- Every row of `.agents/assurance.md` filled.
- The mutation survivors and the native coverage gap lists read; missing
  oracles filed as issues.

**Tests.**

- One test per gap the reading finds, with its oracle, in the test file of
  the stage that built the code.

**Exit criteria.**

- `assurance.yml` green.
- Every `gap #<issue>` row closed, or moved under "After 0.1.0" with a
  reason.

**Design.** [§14](design.md#14-testing).

## Stage 8 — Full CI

**Issue.** [#13](https://github.com/pedrobtz/zuqp/issues/13), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full`.

**Goal.** The full r-actions profile and step-100 gctorture are green on
the default branch's code.

**Work.**

- Dispatch the full set on the default branch; fix everything it finds
  (valgrind, ASan, every platform leg, `nosuggests`, `nold`,
  cran-special), and anything commented on this stage's issue or filed by
  the scheduled gctorture run.
- `time_limit` terminating a solve on every CI leg (design §19,
  criterion 4).

**Tests.**

- One test per failure fixed, failing first.

**Exit criteria.**

- A full-profile run green on the pull request, a dispatched one green on
  the merge commit, and a dispatched step-100 gctorture run green on the
  pull request's last commit.

**Design.** [§13](design.md#13-build-portability-and-cran) and
[§19](design.md#19-acceptance-criteria-for-v010).

## Stage 9 — v0.1.0 readiness

**Issue.** [#14](https://github.com/pedrobtz/zuqp/issues/14), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full`.

**Goal.** The package is versioned and documented as 0.1.0.

**Work.**

- `Version: 0.1.0` and the matching `NEWS.md` heading.
- `cran-comments.md` listing the r-actions CI legs as test environments.
- `urlchecker::url_check()` and `spelling::spell_check_package()` clean.
- The Get started article fully evaluated.

**Tests.**

- None new: the article's evaluated chunks run under `R CMD check`.

**Exit criteria.**

- A full-profile r-actions run green on the merge commit.

**Design.** [§19](design.md#19-acceptance-criteria-for-v010).

## Stage 10 — Review

**Issue.** [#15](https://github.com/pedrobtz/zuqp/issues/15), sub-issue
of [v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `full`.

**Goal.** The release candidate is reviewed twice, with no new feature.

**Work.**

1. `pkg-critical-review`: its blocking and required findings become
   sub-issues of this stage's issue and are fixed in one pull request.
2. `pkg-cran-review`, after those fixes; every FAIL and WARN resolved.

**Tests.**

- One test per finding fixed, failing first.

**Exit criteria.**

- Every blocking and required review issue closed, the `pkg-cran-review`
  table clean, `NEWS.md` reflecting any user-visible fix, and a
  full-profile run green on the default branch, whose head becomes the
  release commit.

**Design.** [§19](design.md#19-acceptance-criteria-for-v010).

## After 0.1.0

- [§2](design.md#2-scope), "Later, when asked": hierarchical QPs and
  variational inequalities, soft constraints, primal and dual starting
  points, the ROI plugin (open question 1), batch solving. None is needed
  for a first release.
- [§20](design.md#20-what-this-rfc-does-not-decide): sparse problems stay
  out.

## Blocking open questions

Each question and its expert recommendation are in
[§17](design.md#17-open-questions).

- Question 5 (which DAQP to vendor, and the design amendments it brings)
  blocks Stage 1.
- Questions 2 (duals and `active`), 4 (`success`), 6 (exactness at the
  solution) and 8 (inputs and the model object) block Stage 2; 2 also
  blocks Stage 3, and 8 Stage 4.
- Questions 3 (binary constraints) and 6 block Stage 5.
- Question 7 (Maros–Mészáros) blocks Stage 6.
