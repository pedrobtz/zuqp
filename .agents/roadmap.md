# zuqp: roadmap

Status: draft 2026-12-26; the design's open questions 2 to 8 decided the
same day (D16 to D22). Implements [design.md](design.md).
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
| 1 | [Vendored DAQP](#stage-1--vendored-daqp) | M | full | [#6](https://github.com/pedrobtz/zuqp/issues/6) | [#25](https://github.com/pedrobtz/zuqp/pull/25) | 2026-12-26 |
| 2 | [One-shot solves](#stage-2--one-shot-solves) | L | full | [#7](https://github.com/pedrobtz/zuqp/issues/7) | [#27](https://github.com/pedrobtz/zuqp/pull/27) | 2026-12-27 |
| 3 | [The quadprog front end](#stage-3--the-quadprog-front-end) | S | quick | [#8](https://github.com/pedrobtz/zuqp/issues/8) | [#28](https://github.com/pedrobtz/zuqp/pull/28) | 2026-12-27 |
| 4 | [Models and warm starts](#stage-4--models-and-warm-starts) | M | full | [#9](https://github.com/pedrobtz/zuqp/issues/9) | [#29](https://github.com/pedrobtz/zuqp/pull/29) | 2026-12-27 |
| 5 | [Semidefinite problems and binary constraints](#stage-5--semidefinite-problems-and-binary-constraints) | M | quick | [#10](https://github.com/pedrobtz/zuqp/issues/10) | [#30](https://github.com/pedrobtz/zuqp/pull/30) | 2026-12-27 |
| 6 | [Test sets, edge cases and benchmarks](#stage-6--test-sets-edge-cases-and-benchmarks) | M | quick | [#11](https://github.com/pedrobtz/zuqp/issues/11) | [#34](https://github.com/pedrobtz/zuqp/pull/34) | 2026-12-27 |
| 7 | [Assurance](#stage-7--assurance) | M | quick | [#12](https://github.com/pedrobtz/zuqp/issues/12) | [#39](https://github.com/pedrobtz/zuqp/pull/39) | 2026-12-27 |
| 8 | [Full CI](#stage-8--full-ci) | M | full | [#13](https://github.com/pedrobtz/zuqp/issues/13) | [#51](https://github.com/pedrobtz/zuqp/pull/51) | 2026-12-29 |
| 9 | [v0.1.0 readiness](#stage-9--v010-readiness) | S | full | [#14](https://github.com/pedrobtz/zuqp/issues/14) | [#55](https://github.com/pedrobtz/zuqp/pull/55) | 2026-12-29 |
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

- `tools/vendor-daqp` fetches DAQP v0.12.1 (`08b456a`, D19) into
  `src/vendor/daqp/{src,include}/` (11 `.c` and 13 `.h` files;
  `multistage.{c,h}` left out) with upstream's `LICENSE` there;
  `src/vendor/PROVENANCE` records tag, commit, archive and per-file
  SHA-256, and the patches (none expected); `tools/verify-vendor` checks
  "upstream plus exactly these patches"; patches, if any, in
  `tools/patches/`.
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
  and clang flags, the Rtools build (`utils.h` includes `<windows.h>`
  under `PROFILING`), and `clock_gettime` under `-std=c99` on glibc (§9).
  D19's amendments are already in the design.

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
[§13](design.md#13-build-portability-and-cran), D19.

**Done.** 2026-12-26. DAQP v0.12.1 is vendored unpatched; design §9 and
§13 record what was measured. Deviations, each dated 2026-12-26:

- The documented example has no published solution: DAQP's C page
  (`docs/docs/c.md`) solves it and prints nothing. `ctest/` uses its
  analytic solution instead: the unconstrained minimiser `(-1, -1)` is
  feasible, so it is the solution, with value `-1`, and the same holds
  for the page's update `f = (-1, 0)`, giving `(1, 0)` and `-1/2`.
- Generated problems are solved twice. At DAQP's defaults
  (`primal_tol = 1e-6`) a constraint within `primal_tol` of active may be
  left out of the working set, so at condition numbers of `1e5` the
  multipliers and active set legitimately differ from the generator's.
  Measured on 1,000 problems per configuration, the defaults are checked
  on `x` (relative `1e-4`) and the value; a second solve at
  `primal_tol = 1e-12` is checked on `x` and the value (`1e-12` times the
  condition number), the multipliers (`1e-7` times it) and the active set
  (exactly).
- `src/zqp_daqp.h` includes `utils.h` only where `ZQP_DAQP_UTILS` is
  defined, never in a file with R's headers (design §9). Stage 4, whose
  model code needs `daqp_update_ldp()` and R's API, wraps that call in a
  C file without R's headers.
- `vendor.yaml` and `platforms.yaml` also run weekly, in the slot, so
  main is checked against the release archive and on each OS.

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
  classes of §10, `zuqp_invalid_model` among them (D22).
- `qp_settings()`: the 19 `DAQPSettings` fields at v0.12.1, `presolve`
  included, under DAQP's name and default; `time_limit = Inf` mapped
  to 0.
- `qp_solve()` without binary constraints: validation and the input
  rules of §6 (D22), packing in `src/zqp_pack.c` (row-major `A`,
  `ms = n`, `±DAQP_INF`, sense flags, `f = NULL` as a zero vector), the
  one-shot path of D14 with §12's ownership and free order, and
  `src/zqp_result.c`: statuses for every flag, `constrained_point` and
  −1 from setup included, and the `unknown` fallback; `success` (D18);
  `duals` and `active` from the final working set, `NA` without success
  (D16); `x` snapped to the active bounds (D20); `regularised` from the
  eliminated problem when elimination ran (D19); `x` named (D22).
- `Matrix` in `Suggests`, for the `Matrix`-input tests (D22).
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
  a row on each side, an equality and an eliminated equality; the
  stationarity identity `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]`
  at zero; an equality the unconstrained solution already meets (active,
  dual 0); `NA` when `success` is `FALSE` (D16), in `test-duals.R`.
- Snap: `x` exactly equal to the bound for every bound in the final
  working set, and within `primal_tol` of the unsnapped point (D20), in
  `test-duals.R`.
- `regularised`: `TRUE` on a singular `H` with equalities that elimination
  removes (D19), in `test-status.R`.
- Statuses: each flag DAQP can be made to return (optimal, infeasible
  from setup for `0·x = 1` and inconsistent duplicate equalities and
  from the solve, iteration limit, time limit), `success` for every
  status (D18), and an unknown code through a test-only C entry point,
  in `test-status.R`.
- §6 mapping rows: `±Inf`, a bound on one side only, `bl == bu`, in
  `test-mapping.R`.
- Refusals: wrong shapes, `NA` and `NaN`, `H` asymmetric past 1e-10
  relative, `bl > bu`, a finite bound at `1e30`, each with its class, in
  `test-validate.R`.
- Inputs and names (D22): double, integer and `Matrix` input, `nearPD()`'s
  result; logical matrices, data frames and a vector `A` refused;
  `A = NULL` and a zero-row `A`; length-1 bounds recycled; `NA` and
  `NaN` refused; `f = NULL`; `x` named from `colnames(H)`, else
  `names(f)`; the four shared fields' types and lengths, in
  `test-input.R`.
- Settings: `qp_settings()` against `daqp_default_settings()` read
  through C at the pin, all 19 fields, in `test-settings.R`.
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

**Design.** [§5](design.md#5-public-r-api-complete-v010-surface),
[§6](design.md#6-problem-mapping), [§8](design.md#8-numerical-policy),
[§10](design.md#10-errors), [§11](design.md#11-limits) and
[§12](design.md#12-memory-model), D16, D18, D19, D20 and D22.

**Done.** 2026-12-27. The decisions the stage settled are dated in design
§5, §6, §8 and §11. Deviations, each dated 2026-12-27:

- `qp_solve()` takes `H = NULL` already: refusing `H = NULL` without `f`
  needs the path, and `regularised` is tested on it. Stage 5 keeps the
  LP and semidefinite oracles, `eps_prox`'s three meanings and `polish`.
- The dimension limit is `n <= 46339`, not `INT_MAX`: DAQP forms its
  factor's size as an `int` product (zuqp#26, design §11).
  `n * nrow(A)` and `n + nrow(A)` are limited to `INT_MAX`. The C
  guard on `n * nrow(A)` cannot be reached from R without a 16 GB `A`,
  so only R's copy of it is straddled.
- `iter_limit` stops a solve reporting `k` iterations at `k - 1` and at
  `k`, and lets it finish at `k + 1`: DAQP's loop runs while the count is
  below the limit (design §11). The straddle tests that convention.
- The warning at `n = 5001` is straddled through `zqp_prepare()`, and
  through `qp_solve()` with the solve replaced by a recorder: a dense
  problem that size needs 100 MB for DAQP's factor.
- `eps_prox = 0` with a singular `H` is a `zuqp_setup_error` naming
  `nonconvex`, not a status: DAQP's factorisation runs in setup
  (design §8).
- `test-conditions.R` and `test-result.R` were added for the condition
  classes, the C guards and `print()`; the settings tests also read
  `DAQPSettings` from `types.h`.

## Stage 3 — The quadprog front end

**Issue.** [#8](https://github.com/pedrobtz/zuqp/issues/8), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. R only, on Stage 2's C.

**Goal.** `qp_solve_quadprog()` takes `solve.QP()`'s arguments and returns
its exact list shape, so migration is a rename.

**Work.**

- `qp_solve_quadprog(Dmat, dvec, Amat, bvec, meq = 0)`: columns as
  constraints, the first `meq` equalities, `bvec` the lower side; the
  result's `solution` (unnamed), `value`, `unconstrained.solution`,
  `iterations` (`c(iterations, NA_integer_)`),
  `Lagrangian = abs(duals[n + seq_len(q)])` and
  `iact = which(active[n + seq_len(q)])`, `0L` when empty (D16);
  `zuqp_infeasible` where `solve.QP()` stops.
- The Get started article's quadprog section evaluated.

**Tests.**

- Shape: names, types and lengths identical to `solve.QP()`'s on the same
  inputs, in `test-quadprog.R`.
- Values: `solution`, `value` and `unconstrained.solution` to 1e-8,
  `Lagrangian` (equalities up to sign), `iact` as a set and `0L` when no
  constraint is active, on random problems and on `?solve.QP`'s example,
  in `test-quadprog.R`.
- Infeasible: `zuqp_infeasible` exactly where `solve.QP()` reports
  inconsistent constraints, in `test-quadprog.R`.
- `meq`: 0, `q` and `q + 1` (refused), and inputs `solve.QP()` accepts,
  `nearPD()`'s `Matrix` result among them (D22), in `test-quadprog.R`.

**Exit criteria.**

- `R CMD check` passes on the quick profile.
- Every `**Tests.**` line exists, compares with `solve.QP()`, and was seen
  to fail.

**Design.** [§5](design.md#5-public-r-api-complete-v010-surface), D5
and D16.

**Done.** 2026-12-27. The decisions the stage settled, and the
differences from `solve.QP()` it tests as differences, are dated in
design §5 and §10. Deviations, each dated 2026-12-27:

- The limits of §11 are straddled for `qp_solve_quadprog()` too, in
  `test-limits.R`: `n` at 46338, 46339 and 46340 and the warning at
  4999, 5000 and 5001, with the conversion to a dense matrix replaced by
  a recorder; `n * q` and `n + q` refused past `INT_MAX`, and at the
  limit and below it let through to the next check, `bvec`'s length,
  since a `bvec` of length `q` would take 8 GB.
- `zqp_prepare()` takes the names its messages give the arguments, so
  `qp_solve_quadprog()`'s refusals name `Dmat`, `dvec`, `Amat` and
  `bvec`; and it warns `zuqp_large_problem` before it converts the
  matrices rather than after.
- The KKT conditions are checked on quadprog's own problem by a helper
  of their own (`quadprog_kkt()`, `helper-quadprog.R`), with the
  equalities' multipliers fitted by least squares, since their sign is
  either; it and the infeasible-problem maker have tests in
  `test-helpers.R`.
- Signature unchanged: no `factorized` argument (design §5), so a
  `factorized = TRUE` call is refused, never solved as if `R^-1` were
  `D`. Superseded 2026-12-27 by a pull request outside the stages:
  `factorized = FALSE` is now an argument, and `TRUE` takes `J = R^-1`
  as `solve.QP()` does (design §5).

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
- The model object (D22): a classed list around a bare external
  pointer; `qp_update()` returns `invisible(m)`, with `NULL` meaning
  unchanged; copies share the workspace, with no copy function; a
  restored model raises `zuqp_invalid_model`, checked in C before any
  dereference; a model created with `f = NULL` takes later `f` updates.
  Refusals checked before the workspace is touched: a changed equality
  status, changed dimensions, `H` on an LP model.
- The active set kept after every status (D22); an update DAQP refuses
  redone before the next solve (D19).
- `format()` and `print()` for the model.
- The Get started article's model section evaluated.

**Tests.**

- Warm equals cold: a model updated `k` times gives each cold
  `qp_solve()`'s `x` and status, for updates of `f`, bounds, `H` and `A`;
  iterations recorded, not asserted, in `test-model.R`.
- Sequences: solve after `infeasible`, after an iteration limit, after a
  refused update (it reports on the updated problem, not the previous
  one, D19); update after a refused update; a refused equality change;
  `qp_update(H =)` on an LP model; an `f` update on a model created with
  `f = NULL`; `qp_update()`'s invisible return; a model restored by
  `readRDS()` (`zuqp_invalid_model`); a copy sharing the workspace; each
  against its documented terminal state, in `test-model-state.R`.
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
[§12](design.md#12-memory-model), D7, D12, D19 and D22.

**Done.** 2026-12-27. The decisions the stage settled, and the warm and
cold iteration counts it measured, are dated in design §7 and §10.
Deviations, each dated 2026-12-27:

- The model is two C files, as Stage 1 asked for code that calls
  `daqp_update_ldp()`: `src/zqp_model_run.c` holds every DAQP call and
  includes no R header, and `src/zqp_model.c` the R side, the external
  pointer and its finalizer.
- Warm equals cold compares the multipliers and the value too, to 1e-8,
  and checks the warm solve's KKT residuals; and the updates of the
  rows' sides are a kind of their own, apart from the bounds.
- The sequences include an update DAQP refuses with a flag other than
  −1 (`nonconvex`, from a singular `H` with `eps_prox = 0`), a problem
  DAQP finds infeasible at setup, and the refusals of dimensions and
  values, each with the model checked against its control afterwards.
- The unwind guard raises an R error inside `qp_update()` from a mocked
  helper, after `f` has passed its check and before the bounds have, so
  an update that wrote `f` first fails it. In C every refusal comes
  before the first write to the model, and nothing from that write to
  DAQP's flag calls R; the refusal tests check the model after each of
  C's refusals.
- The fork guard runs on Linux and macOS through
  `parallel::mcparallel()`; Windows has no `fork()`. It is skipped under
  valgrind, as zufft's is: a forked child leaves by `_exit()`, and
  valgrind then reports the parent's thread state (cli's thread) as
  possibly lost in the child, though the parent has no leak.
- The owner guard counts the models made and freed in C, through a
  test-only entry point (`zqp_test_model_counts`), as well as running
  under valgrind and AddressSanitizer; a second test-only entry point
  (`zqp_test_foreign_pointer`) makes a pointer of another tag for the
  forged-model test.
- `qp_model()`'s large-problem warning and dimension refusal are
  straddled as `qp_solve()`'s are, with the model's C replaced by a
  recorder.

## Stage 5 — Semidefinite problems and binary constraints

**Issue.** [#10](https://github.com/pedrobtz/zuqp/issues/10), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. It adds paths through C that Stage 2 and 4 built; the
full set sees them in Stage 8.

**Goal.** Semidefinite `H`, LPs (`H = NULL`) and binary constraints solve
as the design and D17, D19 and D20 decide, in one-shot solves and in
models.

**Work.**

- The LP and semidefinite paths, `regularised`, and `eps_prox`'s three
  meanings (§5, §8); the opt-in `polish` setting, zuqp's own, re-solving
  the free block of the final working set with the original `H` (D20).
- `binary` and `binary_rows` for `qp_solve()` and `qp_model()` (D17),
  with a positive definite or singular `H` and with `H = NULL` (D19),
  zuqp's own checks (finite sides, the combined count at most `n`), and
  the binary set fixed for a model's life, with only the sides
  updatable.
- `duals` and `active` `NA` after branch and bound (D16), and `success`
  for `optimal_inexact` with binary constraints (D18).
- Branch-and-bound limits: `time_limit`, the pruning tolerances, and the
  `feasible` status; `iter_limit` bounding each relaxation, not the tree
  (D19).

**Tests.**

- Semidefinite accuracy: zuactglm's inner-problem cases in the split form
  with `qp_settings(primal_tol = 1e-12, polish = TRUE)`, against a port
  of its brute-force oracle (MIT, same author), coefficients to 1e-9 and
  the zero and bound pattern exactly; and without `polish`, `x` exactly
  on its active bounds (D20), in `test-semidefinite.R`.
- LPs: small LPs with published optima, an unbounded LP, `regularised`
  `TRUE`, in `test-semidefinite.R`.
- Binary constraints: brute-force enumeration of the binaries on random
  MIQPs with a positive definite and with a singular `H`, a knapsack with
  a known optimum, binary rows, an MILP, and the same through a model
  after updates of the sides (with `presolve` on); an infinite binary
  side refused; `duals` and `active` `NA` and `success` per D18, in
  `test-binary.R`.
- Limits: `length(binary) + length(binary_rows)` at `n - 1`, `n` and
  `n + 1`; `time_limit` stopping a branch and bound with an incumbent
  (`feasible`) and without (`time_limit`); `iter_limit` bounding each
  relaxation, not the tree (D19), in `test-limits.R`.

**Exit criteria.**

- `R CMD check` passes on the quick profile.
- Every `**Tests.**` line exists, compares with its oracle, and was seen
  to fail.

**Design.** [§2](design.md#2-scope), [§6](design.md#6-problem-mapping),
[§8](design.md#8-numerical-policy) and [§11](design.md#11-limits),
D17, D19 and D20.

**Done.** 2026-12-27. The decisions the stage settled (the `polish`
field, the binaries' indices and defaults, the polish algorithm, the
binary snap) and what it measured (`eps_prox`, the unbounded LP, the
branch-and-bound limits) are dated in design §5, §6, §8 and §11.
Deviations, each dated 2026-12-27:

- The inner problems are solved in two forms. With the box as bounds on
  `p` and `q`, the coefficients meet 1e-9 and the zero and bound
  patterns are exact, at scales 1e-3, 1 and 1e3. With the box as rows
  of `A` beside `p, q >= 0`, the coefficients meet 1e-9 at 1e-3 and 1e3,
  but the patterns are not asserted: rows are not snapped (D20).
- "Without polish, `x` exactly on its active bounds" is checked at scale
  1 with `primal_tol = 1e-12`, together with DAQP's own point missing
  some of those bounds, so the test sees the snap do the work; and the
  same file checks that without polish some case misses 1e-9 at scale
  1e-3, which is why polish exists.
- The binary MIQPs with a singular `H` compare the value only, to 1e-6,
  as `x` is not unique there.
- Beyond the list: polish kept and refused on made-up outcomes, one per
  check it makes; `eps_prox`'s three meanings by hand; LPs as models,
  warm against cold; QPs with a singular `H` built from their KKT
  conditions; the binaries snapped to their sides after a branch and
  bound, at `primal_tol` and past it; the pruning tolerances against
  the knapsack's optimum; polish's sign and rank tolerances at their
  limits and either side; and `binary` and `binary_rows` refused as
  indices, on every kind of bad value.
- Under gctorture the new tests collect what differs and assert once,
  as an expectation costs 0.2 to 0.4 s at step 500, and the settings
  refusals, which took 37 s, now do too. The eight test files the stage
  touched took 87.2 s at step 500 locally, against 82.6 s for the six
  of them that existed before, so the suite grew by about 5 s, and
  `quick-step` stays at its default.
- A test helper read `problem$binary`, which matched `binary_rows`
  partially when no `binary` was given, and made the binary-rows
  enumeration look like a DAQP defect; the helpers read
  `problem[["binary"]]` now, with a test of their own.

## Stage 6 — Test sets, edge cases and benchmarks

**Issue.** [#11](https://github.com/pedrobtz/zuqp/issues/11), sub-issue of
[v0.1.0](https://github.com/pedrobtz/zuqp/issues/4).

**CI.** `quick`. Tests and tools only; the larger test set runs in its own
gated workflow.

**Goal.** zuqp is measured against the standard QP test set and every
edge case of §14, and the §15 performance targets are measured and
recorded.

**Work.**

- Maros–Mészáros as D21 decides, with no QPS reader in the package: a
  script under `tools/` that generates the CRAN-tier fixture (the 26
  CUTE-origin problems from `ralna/SIF` at a pinned commit, plus
  QPTEST, about 36 KB) under `tests/testthat/fixtures/` with its
  provenance and the BSD-3-Clause notice in `inst/COPYRIGHTS`; the CI
  tier, the 72 dense problems of `qpsolvers/maros_meszaros_qpbenchmark`
  at a pinned commit converted inside the job, in a gated workflow of
  zuqp's own, with an expected-failure list starting at QCAPRI and
  QFORPLAN; reference objectives from `00README.QP`'s OPT column.
- Each §14 edge case as a permanent regression test.
- `tools/run-benchmarks` against `quadprog`, `osqp` and
  `ROI.plugin.qpoases`, with results recorded in the design (§15).

**Tests.**

- Maros–Mészáros, CRAN tier: objectives against `00README.QP`'s OPT
  column to 1e-6 × max(1, |f*|) (HS268 and S268 against 0, not the
  listed 5.7e-7), and scaled KKT residuals, in `test-maros-meszaros.R`.
- Maros–Mészáros, CI tier: the same on the 72 problems, in its own
  workflow, against its expected-failure list.
- Edge cases: each against an analytic answer or `solve.QP()`, in
  `test-edge.R`.
- Benchmarks: the §15 targets, measured and recorded (not asserted).

**Exit criteria.**

- `R CMD check` passes on the quick profile, with the CRAN test run
  under 15 seconds.
- The CI-tier workflow is green and gated as the shared `ci.md` rules
  require (`assurance.yml` reports no ungated job).

**Design.** [§14](design.md#14-testing) and
[§15](design.md#15-performance-targets), D21.

**Done.** 2026-12-27. The decisions it settled (which 26 problems, how
they are decoded, what "dense" means, the pin) and the measurements are
dated in design §14 and §15. Deviations, each dated 2026-12-27:

- **The 72 dense problems.** They are those with at most 1000 variables
  and at most 1000 rows. qpbenchmark's own dense filter counts every
  finite side and every bound as a constraint, and keeps 62.
- **The pin.** The CI tier pins qpbenchmark at `afa738d`, whose data is
  the data at `0cae37f`, where #18 was measured.
- **The fixture is 52 KB, not about 36 KB.** It stores `H` and `A`
  dense.
- **The 26 SIF files go through SIFDecode and CUTEst.** A SIF file is a
  program (loops, parameters, element and group functions), so the
  generator builds SIFDecode v3.1.2 and CUTEst v2.7.3. It checks the
  result three ways: against CUTEst at a second point, against the
  README's dimensions, and by clarabel reaching OPT. A clean rebuild
  reproduced the fixture byte for byte.
- **QPTEST is transcribed from the set's QPTEST file.** Its objective
  has no constant term.
- **"Infeasible bounds" is two tests.** Crossed bounds are refused as
  `zuqp_invalid_argument` (design §6). Bounds that each hold, but that
  no row can meet, give the `infeasible` status.
- **QCAPRI's outcome depends on the platform (#18).** The roadmap starts
  the expected-failure list "at QCAPRI and QFORPLAN", but CI's x86_64
  Linux solves QCAPRI. So do macOS arm64 builds made with
  `-ffp-contract=off`; Apple clang's default FMA contraction is what
  makes DAQP call it infeasible there. QCAPRI is expected to fail only on
  `aarch64-apple-darwin`, and QFORPLAN everywhere.
- **Two of §15's targets are not met (#33).** Single solves are slower
  than `solve.QP()` below `n = 50`, and the wrapper's overhead at
  `n = 10` is 109 µs against the 20 µs target. The warm-start target,
  §19's acceptance criterion, is met at 16.9×. The benchmarks record
  these numbers and assert none of them.
- **The CRAN test run takes 9.2 s locally.**
- **No case in the stage hits #31.** All 72 CI-tier problems were
  checked, LP-like ones with small costs such as QPCBLEND among them,
  and so was every edge case. #31's remedy comes in a separate pull
  request (see "Outside the stages").
- **The gctorture floor.** Under gctorture, `test-maros-meszaros.R`
  solves 7 of the 27 problems. Locally, at step 500, the full set cost
  2.6 s more. `test-maros-meszaros.R` takes 3.4 s and `test-edge.R`
  3.8 s.
- **`quick-step` is now 600.** On #34 at step 500, the wide step's test
  run took 9m36s (testthat 541.5 s) of its 10-minute budget. That is
  past the 9 minutes at which the brief said to widen it, so it is now
  600, which took 7m14s (testthat 407.5 s). Stage 6's own files took
  1.4 s (`maros-meszaros`) and 3.2 s (`edge`) of the 541.5 s. The rest
  of the growth since Stage 5's 493.2 s is runner speed and #32.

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

**Done.** 2026-12-27. `alloc-failure` and `mutation` are `done`, and
`assurance.yml` reports 0 problems. Design §11 and §14 record what the
two runs found. Deviations, each dated 2026-12-27:

- **Mutation runs over a new suite, `ctest/zqp-test.c`.** `ctest/` had
  tested only DAQP, which is vendored and excluded. zqp-test checks
  zuqp's four plain-C files, and Mull mutates only those. DAQP is
  upstream's code; zuqp's other C calls R and is checked by the R suite.
  The mutants are built under AddressSanitizer, so a loop bound moved
  past an array is killed. Survivors went from 76 of 341 (77%) to 46
  (86%). Each of the 46 is read in design §14, and none is a real gap.
- **The allocation sweep exempts `zuqp.so`.** With nothing exempt, it
  found #38: DAQP checks no allocation, most failures crash, and a null
  `work->v` solves at a wrong point. Its remedy is undecided, so #38 is a
  `gap #38` row. A model's own arrays are failed through a test hook in
  `src/zqp_model_run.c`, `zqp_model_fail_alloc()`, which is test-only
  code in the package, as `zqp_test_model_counts` is.
- **Two gaps stay open.** #35 (binaries with a singular `H` and small
  costs) and #38 are bugs whose remedies the maintainer has not
  decided. Moving a wrong-result bug past the release is the
  maintainer's decision, so neither is moved under "After 0.1.0".
  Stage 10 (Review) decides them at the latest. #35 was fixed on
  2026-12-28, outside the stages (see there), and #40 took its place.
- **The coverage gaps were read.** The R side's one-sided conditions
  that a test can reach are now covered: the model's allocation
  failures, and the C check of `A` in an update. The rest are internal
  guards that R's validation makes unreachable, or test-only entry
  points. The plain-C ones are covered by `zqp-test`.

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

**Progress.** 2026-12-28. The full set was dispatched on `bf2f54d` (main
after #49): R-CMD-check, native-checks, platforms, maros-meszaros, vendor,
alloc-failure, mutation and step-100 gctorture, each green
([#13](https://github.com/pedrobtz/zuqp/issues/13) links the runs). It
found one gap, in the caller rather than the code: `R-CMD-check.yaml` left
`nosuggests` and `nold` off, r-actions' default, so the full profile
skipped two of the legs this stage names. Both are on now, in the full
profile only. `time_limit` stops a solve on every leg: `test-status.R`'s
"time_limit stops a solve with time_limit" runs unskipped on each R CMD
check leg, and `ctest/daqp-test.c`'s `timer` group on each platform.
The stage stays open until the fixes for #40 and #50, which the
maintainer wants in 0.1.0, are merged: its closing evidence is a full run
green on the main commit that includes them.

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

**Progress.** 2026-12-29. `Version: 0.1.0` and its `NEWS.md` heading;
`cran-comments.md` lists the legs of the full profile, `native-checks`
and gctorture as its test environments. `urlchecker::url_check()` found
nothing; `spelling::spell_check_package()` found names and terms only,
now in `inst/WORDLIST`. The Get started article had no `eval = FALSE`
left: every chunk already ran under `R CMD check`. `DESCRIPTION` has no
`Remotes:`.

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

## Outside the stages

- **Small costs (#31, D23).** 2026-12-27, in a pull request of its own
  after Stage 6. An LP whose costs are all below 1 in size is solved
  scaled by a power of two, and an optimum of the proximal path is
  checked against the KKT conditions. `test-small-costs.R` carries its
  tests; design §8 has the threshold and its evidence. A singular `H`
  with binaries and small costs is not covered (#35).
- **Branch and bound on the proximal path (#35, #37, D18 as
  amended).** 2026-12-28, in a pull request of its own after Stage 7.
  The incumbent's leaf is solved again as a continuous problem, and a
  result it does not certify to 1e-8 of the objective's terms is
  `optimal_inexact` without success; a binary with no curvature is
  regularised exactly. `test-binary-check.R` and `ctest/zqp-test.c`'s
  `binary` group carry the tests, and design §8 the threshold, `delta`
  and the evidence. A wrong binary choice is not caught (#40), and the
  maintainer decides it, as for #38, by Stage 10 at the latest.

- **Small solves (#33).** 2026-12-28, in two pull requests after Stage
  7: the default settings checked once, when zuqp is built, then a fast
  path for `zqp_prepare()` with its value checks in C.
  `test-settings.R` and `test-prepare.R` carry the tests. Design §15's
  targets are amended (zuqp's overhead, R and C, below 20 µs at
  `n = 10`; faster than `solve.QP()` from `n = 20`) and met.

## After 0.1.0

- [§2](design.md#2-scope), "Later, when asked": hierarchical QPs and
  variational inequalities, soft constraints, primal and dual starting
  points, the ROI plugin (open question 1), batch solving. None is needed
  for a first release.
- [§20](design.md#20-what-this-rfc-does-not-decide): sparse problems stay
  out.

## Blocking open questions

None. On 2026-12-26 the maintainer accepted the expert recommendations
on questions 2 to 8 exactly as written; they are D16 to D22 in
[§16](design.md#16-decisions), with the evidence in
[§17](design.md#17-open-questions), and the stages above carry their
consequences.
