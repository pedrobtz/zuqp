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
symbols, and the r-actions callers; no R functions yet. The roadmap,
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

To be written as stages land; see design §4. So far `src/zuqp.c` holds
`R_init_zuqp` and an empty `.Call` table (each stage that adds a routine
lists it there), and `src/Makevars` and `Makevars.win` set
`PKG_CFLAGS = $(C_VISIBILITY)`. There are no R functions.

## Invariants that are easy to break

These are fixed by the design before any code exists.

- **No `Imports` and no `LinkingTo`** (design §13). `quadprog`, `testthat`
  and `withr` are `Suggests` only.
- **`R_init_zuqp` is the only exported symbol** (design §3, R3). DAQP's
  symbols stay hidden through `$(C_VISIBILITY)`.
- **R vectors are copied into C, never aliased** by a DAQP workspace
  (design §4). R's copy-on-modify cannot see DAQP's pointers.
- **zuqp owns its settings struct**, so it sets `work->settings = NULL`
  before `free_daqp_workspace()` (design §12). Forgetting it is a double
  free.
- **A model's `qp.sense` is `work.sense`** (design §7, D12). A separate
  sense array silently discards the warm start.
- **All DAQP calls go through `src/zqp_daqp.h`** (design §9), so a
  re-vendor touches one file.

## Testing

`test-symbols.R` holds the one invariant that exists so far: the shared
object exports `R_init_zuqp` and nothing else, and routines are reached
through registration only. Its helper, `helper-symbols.R`, is zuprima's,
and has its own tests. The oracles each stage owes are in the roadmap's `**Tests.**`
lists and in [`.agents/assurance.md`](.agents/assurance.md): `quadprog` on
strictly convex problems, generated problems with a known solution, KKT
residuals, and the Maros–Mészáros set.

## Continuous integration

Every workflow calls `pedrobtz/r-actions` at `@v1`, copied from its
`examples/`, except `coverage.yaml`, which holds a write token and is
pinned by commit (v1.57.0). The package has no workflow of its own yet.

<!-- markdownlint-disable MD013 -->
| Caller | Runs |
| --- | --- |
| `R-CMD-check.yaml` | `r-cmd-check.yml`, quick on pull requests; full weekly, on dispatch and under `full-ci`, with a Windows R-devel leg; R-devel Linux legs take the Suggests as binaries (`.github/ci-binaries.R`, r-actions#157) |
| `native-checks.yaml` | `valgrind`, `lto`, `rchk` (blocking), `analyzers`, `cran-special`; `sanitizers` from Stage 1 (r-actions#68) |
| `gctorture.yaml` | the wide step on pull requests under a 10-minute budget; step 100 daily and on dispatch, filing a `gctorture` issue when it fails |
| `coverage.yaml` | covr, and native coverage running `tools/ci-run-tests.R` |
| `assurance.yaml` | `.agents/assurance.md` against the shared rules, `ungated-jobs: fail` |
| `pkgdown.yaml` | the site, with `CLAUDE.md` and `AGENTS.md` kept off it |
<!-- markdownlint-enable MD013 -->

zuqp's weekly slot is **Saturday 17:00–18:00 UTC** (R-CMD-check at :03,
coverage :08, native-checks :13, assurance :38). gctorture runs daily at
17:43 while the roadmap is implemented; it goes weekly, in the slot, once
0.1.0 is released.

The roadmap marks Stages 1 (vendored
DAQP), 2 (the first C that builds R objects around DAQP's memory) and 4
(the model's external pointer and finalizer) `full`, besides the three
closing stages. Dispatch step-100 gctorture before merging Stages 2 and 4.

## Vendored native code

DAQP (MIT), by Daniel Arnström and contributors. Not vendored yet: Stage 1
does it, at the release open question 5 settles (recommended: v0.12.1),
under `src/vendor/daqp/`. Patches: none expected. Fill in the pin,
`PROVENANCE` and any patch when it lands.
