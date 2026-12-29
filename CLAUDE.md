# CLAUDE.md

<!-- markdownlint-disable-next-line MD013 -->
This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Shared conventions

<!-- r-skills: shared-rules -->

The portfolio's shared rules (`workflow`, `r-package`, `ci`, `native-code`,
`correctness`, `assurance`) come from the
[r-skills](https://github.com/pedrobtz/r-skills) plugin's `rules/`, loaded at
session start because of the marker above. Never copy them here. Where this
file and a shared rule disagree, this file wins for this package. Cloud
sessions do not load the plugin and run without them.

## What this is

`zuqp` solves small dense convex quadratic programs (bounds, two-sided
general constraints, equalities, a semidefinite `H` and so LPs, and binary
constraints) through a vendored copy of
[DAQP](https://github.com/darnstrom/daqp), a dual active-set solver in plain
C with no dependencies. It offers `qp_solve()`, a `quadprog`-compatible
`qp_solve_quadprog()`, and warm-started models (`qp_model()`, `qp_update()`,
`qp_solve_model()`) for sequences of nearby problems, which are its fast
path. No runtime dependencies beyond R; `quadprog` is only in `Suggests`, as
the test oracle. It never handles sparse problems (that is `osqp`, `piqp`
and `clarabel`) and is not a modelling language.

The specification is [`.agents/design.md`](.agents/design.md), adopted from
RFC 0011. It outranks this file: `CLAUDE.md` orients, the design decides.
The order of work is [`.agents/roadmap.md`](.agents/roadmap.md), and how the
package meets the assurance rules is
[`.agents/assurance.md`](.agents/assurance.md).

## Current state

Scaffolded 2026-10-13 with `create-pkg.sh` (C via `use_c()`). Stage 0
(#5, 2026-12-26) gave it its identity, routine registration with hidden
symbols, and the r-actions callers. Stage 1 (#6, 2026-12-26) vendored DAQP
v0.12.1 and added `zuqp_info()` and `ctest/`. Stage 2 (#7, 2026-12-27)
added `qp_solve()`, `qp_settings()` and the `zuqp_result` print method.
Stage 3 (#8, 2026-12-27) added `qp_solve_quadprog()`. Stage 4 (#9,
2026-12-27) added the warm-started models: `qp_model()`, `qp_update()`,
`qp_solve_model()` and the `zuqp_model` print method. Stage 5 (#10,
2026-12-27) added binary constraints (`binary`, `binary_rows`) and the
`polish` setting, and tested semidefinite problems and LPs. Stage 6
(#11, 2026-12-27) added the Maros–Mészáros set in two tiers, the
design's edge cases as regression tests, and `tools/run-benchmarks`.
Stage 7 (#12, 2026-12-27) added the `alloc-failure` and `mutation`
workflows and `ctest/zqp-test.c`, zuqp's plain C tested without R.
Outside the stages, on 2026-12-28, #38 was fixed (DAQP's workspace
checked after setup, `zuqp_alloc_error`), and #35 and #37 were fixed (D18 as
amended): a branch and bound's incumbent on the proximal path is
re-solved, and binaries with no curvature are regularised exactly. The
re-solved leaf must pass D23's check at 1e-8 (#40, D18 amended again),
and the leaves one binary flip from it are solved when its multipliers
do not certify them (#40, D18 amended a third time). #42 gave a QP with small
costs an `eta_prox` relative to them (D23's third remedy, Tolerance),
and #47 scaled `H` and `f` of a QP that DAQP would take as diagonal
(D23's Diagonal). #50 and #52 send a boxed QP whose costs dwarf `H` to
DAQP's proximal path (D23's Proximal). Stage 8 (#13, 2026-12-29) ran
the full set green, and Stage 9 (#14, 2026-12-29) set the version to
0.1.0 and wrote `cran-comments.md`. The roadmap,
planned 2026-12-26, takes it to v0.1.0 in eleven stages. Design §17 holds
seven open questions with expert recommendations; the roadmap's "Blocking
open questions" says which stage each one blocks. The repository went
public on 2026-12-26.

## Versions and dependents

The current version's parent issue is
[#4](https://github.com/pedrobtz/zuqp/issues/4) for `v0.1.0`. No package
depends on zuqp through `Imports` or `LinkingTo`. Two published siblings
rely on it:

- `zuactglm` will add zuqp to `Suggests` as a second oracle for its
  penalised inner problem, which a brute-force helper checks until zuqp is
  released (zuactglm design D16). That use is what design open question 6
  is about.
- `zuprima` copies zuqp's result shape and condition conventions: the first
  four fields `x`, `value`, `status` and `success`, of the types design §5
  gives. zuprima's `tests/testthat/helper-result.R` uses design §5 as its
  oracle, so changing those fields breaks zuprima's tests.

## Commands

The shared commands, and the suite as CI's coverage job runs it, shuffled
with its seed printed:

```sh
R CMD INSTALL . && Rscript tools/ci-run-tests.R
ZUQP_TEST_SEED=<seed> Rscript tools/ci-run-tests.R  # replay
```

## Architecture

To be written as stages land; see design §4. So far:

- `src/zuqp.c` holds `R_init_zuqp` and the `.Call` table (each stage
  that adds a routine lists it there). `zqp_test_pack` and
  `zqp_test_result` are test-only entry points, used by
  `tests/testthat/helper-daqp.R`.
- One solve (design §12) runs `zqp_solve.c`: `zqp_pack.c` checks what R
  passed (a failure is a `zuqp_internal_error`) and copies it into
  `R_alloc()` buffers, row-major `A` and `[lower; bl]` among them;
  `zqp_run.c` then owns DAQP's memory from setup to free and includes no
  R header (an `#error` enforces it), so nothing in it can longjmp; only
  then does `zqp_result.c` build the R list: statuses, `success`, the
  snap (the binaries' too, after a branch and bound), `duals` and
  `active`, and the polish when asked. `zqp_polish.c` is the polish
  (design §8, D20), plain C that calls neither R nor DAQP, given work
  arrays `zqp_result.c` takes from `R_alloc()`. `zqp_scale.c` is what
  zuqp does about the proximal path (design §8), plain C too. For D23
  (zuqp#31), `zqp_pack.c` and a model's update of `f` scale an LP's
  small costs by a power of two (`zqp_form_costs()`), and `zqp_result.c`
  undoes it for the duals and the objective, then checks an optimum of
  the proximal path against the KKT conditions. For D23's Tolerance
  (zuqp#42), `zqp_form_eta()` sets `settings.eta_prox` from
  `user_eta_prox` (the caller's), relative to a QP's costs below 1 in
  size; `zqp_form_costs()`, `zqp_fix_binaries()` and a model's update of
  `H` or the bounds call it. For D23's Diagonal (zuqp#47),
  `zqp_form_costs()` scales a QP's `H` and `f` together when every
  off-diagonal entry is within `zero_tol` and the objective is below 1
  (`objective_exponent()`), and `zqp_unscale_objective()` undoes it
  before a model's update. For D23's Proximal (zuqp#50, zuqp#52),
  `zqp_form_prox()` sets `settings.eps_prox` from `user_eps_prox`,
  positive for a boxed QP whose `kappa` is above `ZQP_PROX_RATIO`;
  `zqp_form_costs()` calls it last and `zqp_fix_binaries()` for the
  leaf, and a model's update re-factors `H` when it changes. For D18 as
  amended
  (zuqp#35, zuqp#37), `zqp_regularise_binaries()` gives each binary with
  no curvature `delta` on `H`'s diagonal and `zqp_form_costs()` moves `f`
  and `fval_bound` to match; after a branch and bound on the proximal
  path, `zqp_result.c`'s `resolve()` builds the incumbent's leaf
  (`zqp_fix_binaries()`), solves it with `zqp_run_once()` in buffers of
  its own, with D23's check at `ZQP_BNB_TOL` rather than `ZQP_KKT_TOL`
  (`zqp_kkt_passes()`, zuqp#40), and compares (`zqp_incumbent_gap()`,
  `ZQP_BNB_TOL`). When it passes, `neighbours()` bounds every leaf by
  its multipliers (`zqp_leaf_bound()` against `zqp_leaf_tol()`) and
  solves the leaves one flip away that the bound leaves open with
  `zqp_run_leaves()` (`zqp_run.c`: a QP's in one warm workspace, an
  LP's one-shot), into outcomes allocated before, then snaps and checks
  them after DAQP's memory is freed; a better one (`zqp_leaf_beats()`)
  is the point reported (zuqp#40).
  `solve_raw()`'s attribute `"daqp"` has the re-solve's `resolve_code`
  (`NA` when it did not run), `resolve_gap`, `resolve_kkt` and
  `resolve_kept`, and the one-flip check's `resolve_bound` (the bound
  over the tolerance, 1 or less certifies), `resolve_flips` (the leaves
  solved) and `resolve_better`, each `NA` when the check did not run.
  `zqp.h` is the plain-C struct between them, `zqp_r.h` the
  declarations of the files that use R.
- `R/qp-solve.R` validates every argument (`zqp_prepare()`) before C sees
  it, under the names its caller's arguments have (`labels`), the
  binaries among them (`zqp_binaries()`: the `{0, 1}` default, finite
  sides, the count). Without binaries it tries `zqp_prepare_fast()`
  first (#33): plain double inputs that need no conversion, their values
  checked by `zqp_fast_values` in `zqp_pack.c`. It returns the list or
  `NULL` and never signals; `zqp_prepare_checked()` is the only source of
  errors, warnings and conversions. `R/settings.R` holds the 19 settings
  and zuqp's `polish`, which C reads beside the problem rather than into
  `DAQPSettings`; `qp_settings()` with no argument returns
  `zqp_settings_cache`, checked when zuqp is built, which
  `zqp_settings_arg()` takes without checking again;
  `R/conditions.R` holds the classed
  conditions, and `R/result.R` the `format()` and `print()` methods.
- `src/Makevars` and `Makevars.win` (alike but for a comment) set
  `-DPROFILING`, DAQP's include path and `PKG_CFLAGS = $(C_VISIBILITY)`,
  and list DAQP's objects between `BEGIN`/`END DAQP_OBJECTS` markers that
  `tools/vendor-daqp` writes. `.gitattributes` keeps `src/vendor/` out of
  line-ending conversion, so its bytes match `PROVENANCE` on Windows.
- `src/zqp_daqp.h` is the one file that includes DAQP's headers: `api.h`
  always, `utils.h` (`daqp_update_ldp()`, and `<windows.h>` under
  `PROFILING`) only where `ZQP_DAQP_UTILS` is defined first, which a file
  that includes R's headers must not do (design §9).
- A model (design §7, §12) is two files. `src/zqp_model_run.c` holds
  every DAQP call a model makes (setup, `daqp_update_ldp()`, solve, free)
  and, like `zqp_run.c`, includes no R header; it defines
  `ZQP_DAQP_UTILS` for `daqp_update_ldp()`. `src/zqp_model.c` is the R
  side: the external pointer, tagged `zuqp_model`, made with its
  finalizer before the model is allocated, so an R error cannot leave a
  model unowned; and `qp_update()`'s checks, all before the first write
  to the model. `zqp_test_model_counts` (models made and freed) and
  `zqp_test_foreign_pointer` (a pointer of another tag) are test-only
  entry points, and so is `zqp_test_model_fail_alloc`, which arms
  `zqp_model_run.c`'s test hook `zqp_model_fail_alloc(k)`: the k-th
  allocation of the next model fails, and only that model's.
  `zqp_test_model_settings` returns the settings a model's workspace
  reads (its `eta_prox`, formed again on updates, zuqp#42).
  `zqp_test_drop_v` arms `zqp_run.c`'s `zqp_daqp_drop_v(k)`, which frees
  `work->v` after the k-th DAQP setup, as a failed allocation leaves it.
  After every setup that returns, `zqp_daqp_allocated()` checks DAQP's
  workspace, and a missing array is `ZQP_EXIT_NO_MEMORY`, which the R
  side raises as `zuqp_alloc_error` (zuqp#38).
  `R/model.R` validates as `zqp_prepare()` does and keeps only the
  pointer and `x`'s names in the list.
- `R/qp-solve-quadprog.R` is `qp_solve_quadprog()`: quadprog's
  arguments checked under their own names, then `zqp_prepare()` and the
  one-shot solve, then quadprog's list. It is R only.
- `R/info.R` is `zuqp_info()`; `R/daqp-version.R` is generated by
  `tools/vendor-daqp` from `src/vendor/PROVENANCE`. Never edit it.
- `tools/maros-meszaros/` makes and runs the Maros–Mészáros set (design
  §14, D21). None of it is in the tarball, and zuqp itself reads no
  problem files.
  - `make-fixture` writes `tests/testthat/fixtures/maros-meszaros.rds`
    and its `PROVENANCE`. It decodes the 26 CUTE problems with
    SIFDecode, evaluates them with CUTEst through `extract.f90`, and
    `fixture.R` checks the result. It needs gfortran, meson and
    ninja, and clarabel installed in R.
  - `ci-tier.R` converts and solves the 72 dense problems for
    `maros-meszaros.yaml`. `opt.csv` holds `00README.QP`'s OPT column,
    and `expected-failures.csv` the problems that must fail, each
    with its issue and a `fails_on` pattern on `R.version$platform`
    (QCAPRI fails only on macOS arm64).
- `tools/run-benchmarks` measures design §15's targets against
  `quadprog`, `osqp` and `ROI.plugin.qpoases`, against the installed
  zuqp. It prints Markdown and asserts no timing.
- `ctest/` builds DAQP as `src/Makevars` does, without R, and runs
  `daqp-test.c` (`make -C ctest`, `make -C ctest canary`, `make -C ctest
  sanitize`). `generate.c` is a port of DAQP's Julia `generate_test_QP()`
  (problems with a known solution and multipliers). `zqp-test.c` links
  zuqp's four files without R's headers (`zqp_run.c`, `zqp_scale.c`,
  `zqp_polish.c`, `zqp_model_run.c`) and checks them against generated
  problems, `daqp_quadprog()` and answers worked out by hand; it is the
  suite `mutation.yaml` runs, and its `--perturb` canary must fail every
  group. `alloc-test.c` (zuqp#38) links the same files with a second
  build of DAQP, each file compiled with `-include hook.h`, whose
  `malloc()` and `calloc()` go through `hook.c`'s counter; it fails each
  allocation in turn in a forked child and must see no wrong success
  (on Windows, which has no `fork()`, only the runs with nothing failed;
  not under `make sanitize`). None of `ctest/` is
  in the package tarball.
- `tools/alloc-exercise.R` is `alloc-failure.yaml`'s workload: every
  `.Call` path once, each result against its answer by hand; `startup`
  stops it before the first step, for the baseline.

## Invariants that are easy to break

These are fixed by the design before any code exists.

- **No `Imports` and no `LinkingTo`** (design §13). `Matrix`, `quadprog`,
  `testthat` and `withr` are `Suggests` only.
- **`R_init_zuqp` is the only exported symbol** (design §3, R3). DAQP's
  symbols stay hidden through `$(C_VISIBILITY)`, and on Windows through
  `src/zuqp-win.def`, without which R exports every global symbol.
- **R vectors are copied into C, never aliased** by a DAQP workspace
  (design §4). R's copy-on-modify cannot see DAQP's pointers.
- **zuqp owns its settings struct**, so it sets `work->settings = NULL`
  before `free_daqp_workspace()` (design §12). Forgetting it is a double
  free.
- **A model's `qp.sense` is `work.sense`** (design §7, D12). A separate
  sense array silently discards the warm start.
- **All DAQP calls go through `src/zqp_daqp.h`** (design §9), so a
  re-vendor touches one file.
- **No R API call while DAQP owns memory** (design §12): `src/zqp_run.c`
  includes no R header. Allocate R objects before setup or after the
  free, never between.
- **R validates whatever C reads** (the shared correctness rules): a new
  argument is checked in `zqp_prepare()` and its type and length again
  in `zqp_pack.c`. DAQP's `int` sizes cap `n` at 46339 (zuqp#26).
- **`p->f` is what DAQP solves, not the caller's costs** (D23): for a
  scaled LP it is `f * 2^f_exp`, and `settings.fval_bound` and
  `abs_subopt` are scaled with it. For a QP with `f_exp > 0` (zuqp#47)
  `p->H` is scaled too: `zqp_objective()` divides `H`'s part by
  `2^f_exp`, and a model's update calls `zqp_unscale_objective()`
  before it writes into `H` or `f`. Anything reported in the caller's
  units (`duals`, `value`) undoes the scaling. Anything in DAQP's units
  (polish, the snap, the KKT check) reads `p` as it is. Under exact
  regularisation (`p->reg`, a QP with binaries) `p->H` holds `delta` on
  the regularised diagonals and `p->f` is formed from `p->f_user`: the
  caller's objective is `zqp_objective()`, which leaves the term out,
  and the re-solve's leaf is the caller's (`zqp_fix_binaries()`). A
  model's update of `f` writes `f_user` and forms `f` again.
- **`settings.eta_prox` is formed, not the caller's** (D23's Tolerance,
  zuqp#42): read the caller's from `user_eta_prox`, and form it again
  (`zqp_form_eta()`) wherever `f`, `H` or a variable's bounds change, a
  hand-built `zqp_problem` in `ctest/` included, or a QP with small costs
  stops on DAQP's absolute 1e-6.
- **`settings.eps_prox` is formed too** (D23's Proximal, zuqp#50): the
  caller's is `user_eps_prox`, which every hand-built `zqp_problem` must
  set; left at 0 by a `memset()`, `zqp_form_prox()` turns regularisation
  off and a singular `H` is refused.

## Testing

`test-symbols.R` holds the shared object's invariants: it exports
`R_init_zuqp` and nothing else, routines are reached through registration
only, and neither the objects nor the linked shared object reference a
symbol CRAN refuses (stdio, `abort`, `exit`, the system RNG). The
forbidden pattern is checked against R's own
`tools:::so_symbol_names_table`, whose rows differ by platform (only
Linux's names `srandom_r`), and must equal the one in
`tools/verify-vendor`. `test-vendor.R` checks the vendored files against
`src/vendor/PROVENANCE`, and `test-info.R` checks `zuqp_info()` against it.
The helpers (`helper-symbols.R`, from zuprima, and `helper-vendor.R`) have
their own tests. DAQP's solutions are checked from C in `ctest/`, whose
`--perturb` canary moves every oracle and must fail every group. The oracles
each stage owes are in the roadmap's `**Tests.**`
lists and in [`.agents/assurance.md`](.agents/assurance.md): `quadprog` on
strictly convex problems, generated problems with a known solution, KKT
residuals, and the Maros–Mészáros set.

Every solve a test makes through `solve_checked()` (`helper-kkt.R`) has its
scaled KKT residuals checked, computed with none of zuqp's code.
`helper-generate.R` is the R port of DAQP's Julia generator, and
`helper-problems.R` makes random strictly convex problems and their
`solve.QP()` arguments. `helper-daqp.R` reaches the test-only C entry
points: the problem as DAQP receives it (`daqp_view()`), a result from a
made-up DAQP outcome (`made_up_result()`), and a solve that keeps DAQP's
unsnapped point (`solve_raw()`). `helper-quadprog.R` holds
`test-quadprog.R`'s oracles: the KKT conditions of quadprog's own problem
(`quadprog_kkt()`), problems in `solve.QP()`'s terms and inconsistent
ones. `helper-model.R` holds the model tests' oracle, a cold `qp_solve()`
of the problem the model holds after each update (`warm_cold_diff()`,
with `updated()` and `random_update()`, tested in `test-helpers.R`), and
twin models, one a control, for the guards. `helper-semidefinite.R`
holds zuactglm's inner-problem cases and its brute-force oracle (ported,
MIT, the same author), the split form, LP vertex enumeration and QPs
built from their KKT conditions; `helper-binary.R` the enumeration of the
binaries, its leaves and random MIQPs, and for `test-binary-check.R`
Klee–Minty with a binary (`km_binary()`, its leaves by hand in
`km_leaf()`), indicators with no curvature (`indicator_miqp()`,
`indicator_leaf()`) and `wrong_success()`, and for
`test-binary-flips.R` the sweep's case 238 (`flip_case_238()`, its
optimum enumerated over certified leaves). Problem lists are read with
`[["binary"]]`, never `$binary`, which would match `binary_rows`
partially. `helper-maros-meszaros.R` reads the fixture (`mm_problems()`),
compares a solve with its reference (`mm_diff()`) and detects gctorture
(`under_gctorture()`, which reads `gctorture2()`'s step without changing
it). Under gctorture, `test-maros-meszaros.R` solves only the seven
problems of `mm_floor`; the full set cost 2.6 s more at step 500 locally.
`helper-prepare.R` holds `test-prepare.R`'s oracle: the fast path of
`zqp_prepare()` against its checked path on every kind of input
(`prepare_verdict()`, `prepare_cases()`).
`test-edge.R` holds design §14's edge cases, each against an analytic
answer or `solve.QP()`. `helper-small-costs.R` holds the LPs with known
optima at small scale (Klee and Minty's cubes, Chvátal's example, Wyndor
Glass, planted optima) and `small_cost_diff()`, which compares in the
problem's own units, for `test-small-costs.R` (D23), and three QPs of
zuqp#42's sweep with optima certified by their active sets
(`s1_small_cost_cases()`, checked by `active_set_certificate()`;
`certified_diff()`). `kkt_certified()` certifies the KKT point of the
active set a guess names, in base R, and `certified_leaf()` is
enumeration's leaf from it, for `test-tiny-h.R` (zuqp#50, zuqp#52).
Test files define nothing at file scope: `devtools::test(shuffle =
TRUE)` runs their top level out of order.

## Continuous integration

Every workflow calls `pedrobtz/r-actions` at `@v1`, copied from its
`examples/`, except `coverage.yaml`, which holds a write token and is
pinned by commit (v1.57.0). The package's own per-OS checks are steps of
`tools/ci/platform.sh`, which `platforms.yaml` runs.

<!-- markdownlint-disable MD013 -->
| Caller | Runs |
| --- | --- |
| `R-CMD-check.yaml` | `r-cmd-check.yml`, quick on pull requests; full weekly, on dispatch and under `full-ci`, with a Windows R-devel leg; R-devel Linux legs take the Suggests as binaries (`.github/ci-binaries.R`, r-actions#157) |
| `native-checks.yaml` | `sanitizers` (UBSan legs and ASan containers, Suggests as binaries; `asan-run` adds `--ignore-vignettes`, r-actions#170), `valgrind`, `lto`, `rchk` (blocking), `analyzers` (`src/vendor` reported, not gated), `cran-special` |
| `vendor.yaml` | `tools/verify-vendor` with every step: the tree against `PROVENANCE`, a fresh re-vendor compared byte for byte, `nm -u` of each DAQP object, and its canaries; a pull request touching `src/vendor/` must change `PROVENANCE` |
| `vendor-upstream.yaml` | an issue when DAQP releases a version newer than `PROVENANCE`'s |
| `platforms.yaml` | `tools/ci/platform.sh` on Ubuntu (gcc and clang), macOS and Windows (Rtools): `ctest/`, its canaries, and ASan and UBSan off Windows; skipped for R-only changes |
| `gctorture.yaml` | the wide step (`quick-step: 600`) on pull requests under a 10-minute budget; step 100 daily and on dispatch, filing a `gctorture` issue when it fails |
| `coverage.yaml` | covr, and native coverage running `tools/ci-run-tests.R` |
| `maros-meszaros.yaml` | zuqp's own: the CI tier of Maros–Mészáros (`tools/maros-meszaros/ci-tier.R`), the 72 dense problems of qpbenchmark at a pinned commit, against `00README.QP` and the expected-failure list; gated by `changes.yml` |
| `assurance.yaml` | `.agents/assurance.md` against the shared rules, `ungated-jobs: fail` |
| `alloc-failure.yaml` | `alloc-failure.yml` over `tools/alloc-exercise.R`, weekly and on dispatch: R's allocations failed one at a time; `zuqp.so`'s own (DAQP's, which it never checks and `ctest/alloc-test.c` fails one by one, design §11, and a model's arrays, which the test hook fails) exempt |
| `mutation.yaml` | `mutation.yml`, Mull over the four plain-C files, `ctest/zqp-test` as the suite, built under AddressSanitizer; weekly and on dispatch, never gating |
| `pkgdown.yaml` | the site, with `CLAUDE.md` and `AGENTS.md` kept off it |
<!-- markdownlint-enable MD013 -->

zuqp's weekly slot is **Saturday 17:00–18:00 UTC** (R-CMD-check at :03,
coverage :08, native-checks :13, vendor :18, platforms :23,
vendor-upstream :28, maros-meszaros :33, assurance :38, alloc-failure :48,
mutation :53). gctorture runs daily at
17:43 while the roadmap is implemented; it goes weekly, in the slot, once
0.1.0 is released.

The roadmap marks Stages 1 (vendored
DAQP), 2 (the first C that builds R objects around DAQP's memory) and 4
(the model's external pointer and finalizer) `full`, besides the three
closing stages. Dispatch step-100 gctorture before merging Stages 2 and 4.

The wide step is 600, not r-actions' 500, since Stage 6 (2026-12-27).
These are the times of the test step, on #34:

| Head | Step | Test step | testthat |
| --- | --- | --- | --- |
| `fe92bef` | 500 | 9m36s | 541.5 s |
| `648f23b` | 600 | 7m14s | 407.5 s |

At 500 that was past the 9 minutes the budget leaves room for. Stage 5's
last runs were 7m54s and 8m45s at 500, and runner speed alone moves
unchanged files by up to 50%. Stage 6's own files took 1.4 s
(`maros-meszaros`, with its floor) and 3.2 s (`edge`) at 500, so the
growth was mostly the runner and #32. Widen the step again, rather than
gating tests, when the test step passes about 9 minutes.

## Vendored native code

DAQP (MIT), by Daniel Arnström and contributors, at release v0.12.1
(`08b456a`, design D19), under `src/vendor/daqp/` (11 `.c`, 13 `.h`,
`LICENSE`; `multistage.{c,h}` left out). Patches: none. DAQP has no stdio,
`abort`, `exit` or `rand`, only an unused `<stdio.h>` include.
`src/vendor/PROVENANCE` records the tag, commit, archive SHA-256, per-file
SHA-256 and patches; `inst/COPYRIGHTS` and `Authors@R` carry the licence
and authors.

- Never edit `src/vendor/`, `R/daqp-version.R` or the `DAQP_OBJECTS`
  block by hand: run `tools/vendor-daqp <tag>`, which writes all of them.
  A patch goes in `tools/patches/` (applied in order with `patch -p1`
  inside `src/vendor/daqp/`) and is listed in `PROVENANCE` by the script.
- Then `tools/verify-vendor` (offline), `CI=true tools/verify-vendor`
  (also re-vendors, runs `nm -u` and the canaries), `make -C ctest`, and
  `devtools::check()`.
