# RFC 0011: `zuqp`, dense quadratic programming in R with DAQP

Adopted from [RFC 0011](https://github.com/pedrobtz/packages/blob/4f68a5fa8568d9a182b6e8bc5d29c9d4872acb47/rfcs/started/0011-zuqp-quadratic-programming.md)
on 2026-10-28. This file is the single source of truth for the design; the
RFC is now a pointer here.

- **Status:** Adopted. This file is the package's `.agents/design.md`;
  `.agents/roadmap.md` carries the stages and their exit criteria. Each
  decision in section 16 stays the maintainer's until a stage records it.
  Revised 2026-10-13 against the DAQP source (see section 21), and
  2026-12-26 with the decisions D16 to D22 on open questions 2 to 8 (see
  section 22). D23, on small costs (zuqp#31), was added 2026-12-27
  (section 8) and amended 2026-12-28 (zuqp#42, zuqp#47, zuqp#50).
- **Date:** 2026-10-09; revised 2026-10-13 and 2026-12-26.
- **Package:** `zuqp` (repository skeleton created; neither `zuqp` nor
  `daqp` was in CRAN's package index on 2026-10-13). Vendors DAQP.
- **Source:** the DAQP repository (`darnstrom/daqp`) at `master` commit
  `361ce54` (2026-10-08; "Eliminate the equality constraints of a problem
  with a factored Hessian"); `master` had moved to `ce6204e` (2026-10-10,
  one commit later) when this revision was made. The latest tag is
  `v0.10.3` (`29a8987`, 2026-10-02), five commits behind `361ce54`; those
  five commits touch seven files in `src/` and `include/` and add the
  exit flag `DAQP_EXIT_FEASIBLE` (§5), so the tag and the commit are not
  interchangeable (§9). Read: `include/api.h`, `include/types.h`,
  `include/constants.h`, `include/utils.h`, `src/*.c` (ten files; 6,438
  lines with the thirteen headers), `docs/index.md`,
  `docs/docs/{settings,c,miqp}.md`, `LICENSE`, `CMakeLists.txt`, and the
  Python (`interfaces/daqp-python/daqp.pyx`, `setup.py`) and Julia
  (`interfaces/daqp-julia/src/api.jl`) interfaces; Arnström, Bemporad
  and Axehill, "A Dual Active-Set Solver for Embedded Quadratic
  Programming Using Recursive LDLᵀ Updates", IEEE TAC 67(8), 2022; the
  CRAN Optimization task view, which lists no DAQP binding; the
  alternatives review that proposed this package ("DAQP for quadprog: a
  small, library-free C solver; dense active-set, warm starts"). The
  reading was of source, not of a running build; section 13 says what
  the first stage measures. The 2026-12-26 expert review read and built
  DAQP at v0.12.1 (`08b456a`), the release D19 pins; where this file
  cites DAQP's source without a version, it means v0.12.1.

## 1. What zuqp is

`zuqp` solves convex quadratic programs

```text
minimise    ½ xᵀ H x + fᵀ x
subject to  l  ≤ x  ≤ u
            bl ≤ A x ≤ bu
```

through DAQP, a dual active-set solver in plain C with no dependencies,
written for the small dense problems that model predictive control
solves thousands of times a second. In R those are the problems
`quadprog::solve.QP()` has served since the 1990s: portfolio
optimisation, index tracking, constrained least squares, hedging, small
risk-budgeting and calibration steps run in loops.

It is a *solver* package, like `zusat` and `zusmt`. Beyond plain QPs it
exposes what DAQP adds over `quadprog`: box bounds handled as bounds,
two-sided constraints, equality rows, a positive semidefinite `H` (so
linear programs too) through proximal-point iterations, warm starts for
sequences of nearby problems, and binary constraints for small
mixed-integer QPs.

The one-line statement that governs every decision below:

> **Solve small dense QPs exactly as quadprog users expect, faster, and
> make the repeated solve, not the single solve, the fast path.**

## 2. Scope

**In v0.1.0:**

- `qp_solve()`: one QP, with bounds, two-sided general constraints and
  equalities (`bl == bu`).
- Positive semidefinite `H`, including `H = NULL` (linear programs),
  through DAQP's proximal-point iterations.
- `qp_model()`: a reusable model whose `f`, bounds and constraint
  vectors (and optionally `H` and `A`) are updated in place and
  re-solved warm.
- Binary constraints on variables (`binary =`) and on rows of `A`
  (`binary_rows =`), solved by DAQP's branch and bound (D17). At v0.12.1
  the branch and bound also runs with a singular `H` and with `H = NULL`
  (mixed-integer LPs), so binary constraints need no positive definite
  `H` (D19, §6).
- A `quadprog`-compatible front end, `qp_solve_quadprog()`, taking
  `solve.QP()`'s `Dmat, dvec, Amat, bvec, meq` and returning its list
  shape, so migration is a rename.
- Exit status as a classed result field, never a silent wrong answer.
- Every field of `DAQPSettings` reachable through `qp_settings()` (19 at
  v0.12.1), including the branch-and-bound pruning tolerances, the
  equality-reduction policy and `presolve`, plus zuqp's own opt-in
  `polish` (§5, D20).

**Later, when asked:**

- Hierarchical QPs and affine variational inequalities (DAQP has both:
  `setup_daqp_hiqp()`, `daqp_avi()`).
- Soft constraints with weights (`daqp_set_soft_weights()`).
- Primal and dual starting points for one-shot solves
  (`daqp_primal_init_active()`, `daqp_dual_init_active()`).
- An `ROI` plugin (`ROI.plugin.zuqp`), so ROI users reach DAQP.
- Batch solving of many independent problems, possibly in parallel.

**Never:**

- Sparse problems. DAQP is dense by design and its documentation sends
  large sparse problems to OSQP (`docs/index.md`); so does zuqp
  (`osqp`, `piqp` and `clarabel` are on CRAN).
- A modelling language. `CVXR` and `ROI` exist.

## 3. Position in the `zu*` family

The rows for `zu-family.md` (alignment R1):

| | zuqp |
| --- | --- |
| Role | solver |
| R prefix | `qp_` |
| Info function | `zuqp_info()` |
| Root condition class | `zuqp_error` |
| Public C prefix | none; internal `zqp_` / `ZQP_` |
| From C | no C API in 0.1.0 |
| Hides symbols | yes, from Stage 0 (R3) |
| Vendored code | DAQP (MIT) |
| `Depends: R` | 4.1 (R2) |
| Language | en-GB (R2) |

The solver packages are the family's weakest on conventions (alignment
R9: `zusat` and `zusmt` raise bare `stop()` and have no info function).
zuqp starts with R9 satisfied, so it can serve as their template.

**Relationships.** None with other family packages: DAQP needs no
buffers, parsing or big integers. `zuprima` (RFC 0012) is the sibling for
derivative-free problems, and both follow the same result shape (§5).

**Consumers.** Portfolio and risk code (mean-variance, minimum tracking
error, risk parity steps), constrained regression, MPC-style
simulations in R, and every package that calls `solve.QP()` in a loop
(about two hundred reverse dependencies of `quadprog`).

**What exists elsewhere.**

- `quadprog` (CRAN; last release 2019): Goldfarb–Idnani in Fortran
  from the 1980s. Strictly positive definite `D` only; no bounds (they
  must be written as constraint rows); one-sided inequalities; no warm
  start.
- `osqp`, `piqp`, `clarabel` (CRAN): ADMM and interior-point methods,
  strong on large or sparse problems, but not warm-startable in the
  active-set sense and slower per solve on small dense ones.
- `ROI.plugin.qpoases` (CRAN): qpOASES, an online active-set solver in
  C++ reached through the ROI framework. The closest in kind; DAQP
  differs in being plain C with no dependencies, in its binary
  constraints, and in the speed its authors report on small problems.
- `kernlab::ipop()`, `LowRankQP`, `limSolve`: older interior-point and
  special-purpose routines.

The gap: a small, fast, dependency-free dense QP solver with warm starts
and a drop-in path for `quadprog` users.

## 4. Architecture

```text
R (H, f, A, bounds, settings)
   |
   v
validate and pack  (R/qp-solve.R, src/zqp_pack.c)
   - shapes, finiteness, symmetry of H to a tolerance
   - bounds and general constraints concatenated as DAQP expects:
     blower = [l; bl], bupper = [u; bu], ms = n always (§6)
   - A transposed into row-major order (DAQP's layout; the Python
     interface passes a C-contiguous array and the Julia interface
     assigns A' for the same reason)
   - sense flags per constraint: ACTIVE + IMMUTABLE for an equality,
     BINARY for a binary bound or row, 0 otherwise
   |
   v
DAQP  (src/vendor/daqp/, v0.12.1, compiled with -DPROFILING)
   - setup_daqp_main() + daqp_solve() for one solve (what
     daqp_quadprog() does, inlined so the workspace is readable)
   - setup_daqp() + daqp_update_ldp() + daqp_solve() for models
   |
   v
result  (src/zqp_result.c)
   - x snapped to the active bounds of the final working set, and
     polished when asked (D20)
   - objective, duals (lam) and active (the working set) per D16,
     iterations, nodes, times, whether proximal regularisation was
     used (n_prox, of the eliminated problem when elimination ran),
     exit flag mapped to a status string and success (D18)
```

A model (`qp_model()`) is an external pointer to a `DAQPWorkspace` plus
the problem arrays it points into, all allocated in C and freed by one
finaliser. R vectors are copied in, never aliased, so R's copy-on-modify
cannot change a workspace behind DAQP's back.

One-shot solves do not call `daqp_quadprog()`. That function builds a
workspace on its stack, solves, and frees it, so nothing but
`DAQPResult` survives; zuqp does the same three steps itself
(`setup_daqp_main()` with `DAQP_UPDATE_unconstrained |
DAQP_UPDATE_eliminate`, `daqp_solve()`, the two `free_daqp_*()` calls
in §12's order) so that it can read `n_prox` before freeing and report
whether the problem was regularised (§8). When equality elimination
ran, `n_prox` is read from the eliminated problem, not from the outer
workspace (D19; that was wrong at `361ce54` too).
`daqp_update_ldp()` is declared in
`include/utils.h`, not `include/api.h`; the Python and Julia interfaces
call it the same way, so it is API in practice (§9).

DAQP calls no R API and prints nothing: its only stdio is an unused
`<stdio.h>` include, there is no `printf`, `exit`, `abort` or `rand` in
`src/`, and `nm -u` of the objects lists only the allocators, `memcpy`,
`memmove`, `memset`, `sqrt` and `clock_gettime` (checked at v0.12.1,
D19). The timer
exists only under `#ifdef PROFILING` (`src/utils.c`, `src/api.c`): it is
`clock_gettime(CLOCK_MONOTONIC)` on POSIX and `QueryPerformanceCounter`
under `_WIN32`. Without `PROFILING`, `time_limit` is never checked and
the result's `solve_time` and `setup_time` are zero. DAQP's own CMake
build and the Python package both define it; so does zuqp (D10, §13).

## 5. Public R API (complete v0.1.0 surface)

```r
# one problem
qp_solve(H, f, A = NULL, bl = NULL, bu = NULL,
         lower = NULL, upper = NULL, binary = NULL, binary_rows = NULL,
         settings = qp_settings())

# quadprog's interface, quadprog's result shape
qp_solve_quadprog(Dmat, dvec, Amat, bvec, meq = 0, factorized = FALSE)

# repeated problems
m <- qp_model(H, f, A, bl, bu, lower, upper, binary = NULL,
              binary_rows = NULL, settings = qp_settings())
qp_update(m, f = , bl = , bu = , lower = , upper = , H = , A = )
qp_solve_model(m)

qp_settings(primal_tol = 1e-6, dual_tol = 1e-12, iter_limit = 10000,
            time_limit = 0, eps_prox = -1e-6, eq_reduction = 0,
            rel_subopt = 0, abs_subopt = 0, fval_bound = Inf,
            presolve = 1, polish = FALSE, ...)
zuqp_info()
```

`qp_settings()` takes every field of `DAQPSettings` under DAQP's name
with DAQP's default (`daqp_default_settings()`), so DAQP's settings page
documents zuqp's; at v0.12.1 there are 19 (D19), and the signature above
shows the ones users will reach for. `presolve` (new since `361ce54`,
default 1) presolves a mixed-integer problem when it is set up and
reruns on every update of a binary model (§7, §15). One setting is zuqp's own:
`polish = FALSE`, which when `TRUE` re-solves the free block of the
final working set with the original `H` (D20, §8). Two defaults differ
from what a `quadprog` user might expect and are documented up front:
`eps_prox = -1e-6` means *automatic* proximal regularisation of a
singular `H` (a positive value forces it, `0` disables it), and
`time_limit = 0` means *no* limit (`Inf` is accepted and mapped to
`0`).

Decided 2026-12-27 (Stage 2): every field is a named argument, so an
unknown name is R's own "unused argument" error, and `polish` arrives
with Stage 5. `fval_bound = Inf` is DAQP's `1e30` (the default since
2026-12-29, zuqp#59, which stores the same `1e30`); the count fields
take whole doubles and become integers; `presolve` takes `TRUE` and
`FALSE`; `qp_solve()` checks a settings list again, so a field changed
after `qp_settings()` is refused or converted as there.

Decided 2026-12-27 (Stage 5): `polish` is the twentieth field, after
DAQP's 19, `TRUE` or `FALSE` and nothing else (a number, `NA` and a
classed logical are refused), and C reads it beside the problem rather
than into `DAQPSettings`, which has no such field. A settings list
without it is refused, as one without a DAQP field is.

**Result** (a list of class `zuqp_result`, the shape `zuprima` shares):

| Field | Meaning |
| --- | --- |
| `x` | solution: double of length `n`, `NA` when there is no solution; named from `colnames(H)`, else `names(f)` (D22); exactly on every bound in the final working set (D20) |
| `value` | objective at `x`: double of length 1 |
| `status` | one of the statuses in the table below: a string, never `NA` |
| `success` | logical, never `NA`: `TRUE` for `optimal` and `soft_optimal`, and for `optimal_inexact` only on a problem with binary constraints; `FALSE` otherwise (D18), and so for an optimum that fails zuqp's KKT check (D23) and for an incumbent of the proximal path that zuqp's re-solve does not certify (D18 as amended, §8) |
| `duals` | DAQP's signed multipliers, bounds first then rows (D16): negative when the lower side is active, positive for the upper side, either sign for an equality, so that `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]` is zero; `NA` when `success` is `FALSE` and after branch and bound; in the caller's units when D23 scaled the costs |
| `active` | logical, DAQP's final working set (D16): an equality the unconstrained solution already meets is active with dual 0; `NA` when `duals` is |
| `regularised` | `TRUE` if DAQP used proximal-point iterations (`n_prox > 0`, read from the eliminated problem when elimination ran, D19); `FALSE` when exact regularisation (§8) left DAQP an `H` that is positive definite |
| `iterations`, `nodes` | DAQP's counters; without binary constraints `nodes` counts proximal iterations (D19) |
| `solve_time`, `setup_time` | seconds, from DAQP's timer |
| `code` | DAQP's raw exit flag, 1 when D23's check makes the status `optimal_inexact`, and DAQP's 1 or 4 when the re-solve does (§8) |

Decided 2026-12-27 (Stage 2): a positive `code` has a point, so `x` is
`NA` exactly when `code <= 0`; `value` is zuqp's `½ x'Hx + f'x` at the
snapped `x`, so the two always agree; `duals` and `active` are `NA`
unless `success`.

`status == "optimal"` stays the strict test. `success` follows what
qpsolvers, ROI, JuMP and zuprima count: an inexact result without
binary constraints is a point DAQP found out of tolerance with nothing
bounding the violation, whereas with binary constraints and a singular
`H` flag 4 is routine and within 1.6e-8 of the optimum in the expert's
probes (D18, §17 question 4). Decided 2026-12-27 (D23): flag 1 counts
only when the result passes zuqp's KKT check, where §8 applies it. A
result that fails is `optimal_inexact` without binaries, so D18's rule
gives `success = FALSE` without a new case. Amended 2026-12-28 (D18,
zuqp#35, zuqp#37): after a branch and bound on the proximal path, flag
1 or 4 counts only when the re-solve of the incumbent's leaf certifies
it (§8). One it does not certify is `optimal_inexact` with
`success = FALSE`, the one case where `optimal_inexact` with binaries
is not a success.

Statuses, one per exit flag in `include/constants.h` at v0.12.1 (D19):

| `code` | DAQP flag | `status` |
| --- | --- | --- |
| 5 | `FEASIBLE` | `feasible` (branch and bound stopped by a limit with an integer-feasible incumbent; not proven optimal) |
| 4 | `OPTIMAL_INEXACT` | `optimal_inexact` (without binaries: a constraint is violated by more than `primal_tol` after cycling; with binaries and a singular `H`: the regularisation can make the incumbent suboptimal by more than the pruning tolerances), a `success` with binaries unless the re-solve does not certify the incumbent (D18 as amended, §8) |
| 3 | `CONSTRAINED_POINT` | `constrained_point` (reserved; a hierarchical QP stopped early, cannot occur in 0.1.0) |
| 2 | `SOFT_OPTIMAL` | `soft_optimal` (reserved; needs soft constraints) |
| 1 | `OPTIMAL` | `optimal`; `optimal_inexact` when the optimum of a proximal solve without binaries fails zuqp's KKT check (D23, §8), or when the re-solve does not certify a branch and bound's incumbent on the proximal path (D18 as amended, §8), with `x`, no duals and `success = FALSE` |
| −1 | `INFEASIBLE` | `infeasible`, from a solve or from setup and update (`0·x = 1`, inconsistent equalities, inconsistent duplicate equalities) |
| −2 | `CYCLE` | `cycling` |
| −3 | `UNBOUNDED` | `unbounded` |
| −4 | `ITERLIMIT` | `iteration_limit` |
| −5 | `NONCONVEX` | `nonconvex` |
| −6 | `OVERDETERMINED_INITIAL` | from setup: a `zuqp_setup_error`; from a solve: `overdetermined_initial` |
| −7 | `TIMELIMIT` | `time_limit` |
| −8 | `UNSUPPORTED` | `unsupported` (hierarchies with prox or AVI; cannot occur in 0.1.0) |

An unknown flag (a re-vendor that adds one) maps to `unknown` with the
raw `code`, never to an error, so the package degrades rather than
breaks.

`qp_solve()` never errors for an infeasible or unbounded problem: the
status says so, including `infeasible` returned by DAQP's setup (D19).
It errors (classed) only for invalid input and for a setup DAQP refuses
(§10).

`qp_solve_quadprog()` maps `solve.QP()` exactly: `Amat` columns are
constraints, the first `meq` are equalities, `bvec` is the lower side,
and the result has `solution`, `value`, `unconstrained.solution`,
`iterations`, `Lagrangian` and `iact`, as `quadprog` returns them. Two
fields have no DAQP counterpart and are documented: `iterations` is
`quadprog`'s length-two vector (`c(total, dropped)`), returned as
`c(iterations, NA_integer_)`; `iact` lists the active constraints in
ascending index order, not in the order `quadprog` added them. With `q`
constraint columns, `Lagrangian = abs(duals[n + seq_len(q)])` and
`iact = which(active[n + seq_len(q)])`, `0L` when none is active, as
quadprog's `iact[1:0]` gives (D16). `solution` is unnamed, as quadprog's
is (D22). On an infeasible problem it raises `zuqp_infeasible`, as
`quadprog` stops.

Decided 2026-12-27 (Stage 3), where the paragraph above was silent;
each was measured against quadprog 1.5.8:

- The equalities' `Lagrangian` stays `abs()`: quadprog's own sign for an
  equality is arbitrary, opposite to `-duals` on 590 of 1,000 random
  problems with equalities and equal to it on the rest, so no sign zuqp
  could give would match it.
- `iact` is `NA_integer_` when `Amat` has no columns, as quadprog's
  `iact[1:0]` of a zero-length vector gives; `0L` needs `q >= 1`.
- `bvec` may be left out, and is then zeros, as in `solve.QP()`.
- `unconstrained.solution` is `solve(Dmat, dvec)` through R's `chol()`,
  as quadprog forms it from its own Cholesky factor, and `NA` when
  `Dmat` is not positive definite. Amended 2026-12-29 (zuqp#64): a
  `Dmat` singular to rounding can factor, with a pivot of rounding, and
  the solution was then of order 1e14. `Dmat` is taken as positive
  definite only when the factor's smallest pivot, squared, is above
  `1e-12` of `Dmat`'s largest diagonal entry. Only `chol()`'s own
  refusal ("the leading minor of order k is not positive", matched in
  the session's language through `gettext()`) is `NA`; any other error
  is raised.
- Any status other than `infeasible` that is not a `success` (D18)
  raises an error of the root class `zuqp_error` alone, naming the
  status: `unbounded` for a semidefinite `Dmat`, or an iteration limit.
  quadprog's list has no status field, so returning it would pass a
  non-solution off as one, and §10's classes have none for it.
- Deliberate differences, documented on the help page and tested as
  differences: an asymmetric `Dmat` is refused (§8), where quadprog
  reads only its upper triangle; logical and character data and a
  fractional or logical `meq` are refused, where quadprog converts them;
  a `bvec` of `-Inf` bounds nothing, where quadprog refuses it; a
  positive semidefinite `Dmat` is solved, and an indefinite one raises
  `zuqp_setup_error`, where quadprog refuses both as not positive
  definite.
- Decided 2026-12-27 (maintainer, after Stage 3, from an expert reading
  of quadprog 1.5.8's `solve.QP.f`, lines 122–161 and 253, and
  `R/quadprog.R:126`), replacing "no `factorized` argument": the
  argument is `factorized = FALSE`, as in `solve.QP()`.
  - `factorized` must be `TRUE` or `FALSE`; anything else (`NA`, `1`,
    `"TRUE"`, `c(TRUE, TRUE)`) is a `zuqp_invalid_argument`. This is a
    listed difference: quadprog passes `as.integer(factorized)` to its
    Fortran.
  - With `TRUE`, `Dmat` holds `J = R^-1`, where `D = R'R`. Only its
    upper triangle and diagonal are read; the lower triangle is ignored,
    as quadprog ignores it, so a full `J` (`J Q` with `Q` orthogonal)
    is read as its upper triangle, and `J` is not checked for symmetry.
    Every entry must still be finite, as quadprog's `.Fortran()` call
    requires. A zero or non-finite diagonal entry is a
    `zuqp_invalid_argument`; the diagonal's signs are free, since `J S`,
    with `S` a diagonal of signs, factors the same `D`.
  - zuqp forms `D` as `crossprod(backsolve(J, diag(n)))`, after
    `zqp_check_dims()` and after `as.matrix()` of a `Matrix` input;
    `backsolve()` reads only the upper triangle. `D` then goes through
    `zqp_prepare()` like any `Dmat`, so the accuracy is DAQP's on `D`,
    not quadprog's on `J` (§17 question 9).
  - `unconstrained.solution` is quadprog's own `J %*% crossprod(J, dvec)`.
- The dimension limits of §11 apply, checked on `Amat`'s dimensions
  before it is transposed or made dense.

## 6. Problem mapping

| User input | DAQP |
| --- | --- |
| `lower`, `upper` (`±Inf` allowed, `NULL` means unbounded) | simple bounds: `ms = n`, rows `1…n` of `blower`/`bupper`, `±DAQP_INF` where unbounded |
| `A`, `bl`, `bu` | general rows `n+1…m`; `±Inf` sides become `±DAQP_INF` |
| `bl[i] == bu[i]` | an equality: `sense = DAQP_ACTIVE + DAQP_IMMUTABLE` (5), set explicitly as DAQP's C docs do |
| `binary =` (variable indices, or a logical vector of length `n`) | `sense = DAQP_BINARY` (16) on bound rows `1…n`: `x_i ∈ {lower_i, upper_i}`, `{0, 1}` when neither side is given (D17) |
| `binary_rows =` (row indices of `A`) | `sense = DAQP_BINARY` (16) on general rows: `A_i x ∈ {bl_i, bu_i}`, nothing between (D17) |
| `length(binary) + length(binary_rows) <= n` | checked by zuqp; past it DAQP's setup returns −6 (D17) |
| `H` positive semidefinite | DAQP's automatic regularisation (`eps_prox < 0`), reported as `regularised = TRUE`; binary constraints allowed (D19) |
| `H = NULL` | linear program: `setup_daqp_ldp()` marks all `n` directions proximal; `f` must then be given; binary constraints allowed, a mixed-integer LP (D19) |
| `f = NULL` (with `H` given) | zero, passed to DAQP as a zero vector, never as a null pointer (D22) |

`ms` is always `n`: DAQP's first `ms` constraints are bounds on the first
`ms` *variables* (`blower[1:ms] ≤ x[1:ms] ≤ bupper[1:ms]`, Julia docs),
so a partial bound set cannot be packed as a shorter block without
reordering variables. Unbounded variables get `±DAQP_INF` instead
(D11). A variable bound on one side only is therefore free, not an
error.

Infinity: DAQP's constant is `DAQP_INF = 1e30`; `±Inf` from R is mapped
to it, and a finite bound at or beyond it is a `zuqp_invalid_argument`
rather than a silent clamp.

Binary constraints are DAQP's general form `A x ∈ {bl, bu}`, split into
two arguments so that neither indexes "bounds then rows", where an
off-by-`n` index would silently hit the wrong constraint (D17).
`x_i ∈ {0, 1}` is the bound case and the documented example. Both sides
of every binary bound or row must be finite: DAQP relaxes an infinite
side and reports `optimal`, so zuqp refuses it (§10).

Decided 2026-12-27 (Stage 5), where the rules above were silent:

- `binary` and `binary_rows` take indices (whole numbers, from 1 to `n`
  or `nrow(A)`, each at most once) or a logical vector of full length
  without `NA`; `NULL` and an empty set are no binaries, and the result
  then has duals. A classed vector, a matrix and an index given when `A`
  has no rows are refused: an index repeated or out of range would
  otherwise name a constraint the user did not mean.
- The `{0, 1}` default applies to a binary variable whose bounds are
  both infinite; one infinite bound with the other finite is refused, as
  it has no second value to take.
- A binary bound or row whose sides are equal has one value: it is an
  equality, `sense = 5`, not `5 + 16`, so it opens no branch. It still
  counts towards `n`, in R and in C, so the limit does not depend on the
  sides; a problem whose binaries are all equalities runs no branch and
  bound and has duals.
- A model keeps its binary set and checks that each update leaves both
  sides of every binary bound and row finite, in C before anything is
  written (§7, §10).

**Inputs** (D22):

- `H`, `A`, `f` and the bound vectors may be double or integer, and the
  matrices any `Matrix` object; dimensions are checked before
  `as.matrix()` (`solve.QP()` takes `nearPD()`'s result, so
  `qp_solve_quadprog()` must too). Logical matrices, data frames and a
  plain vector for `A` are refused.
- `A = NULL` and a zero-row `A` both mean no general rows.
- Bounds of length 1 are recycled to their full length.
- `NA` and `NaN` are refused everywhere, with a message that says to use
  `±Inf`.
- `x` is named from `colnames(H)`, else `names(f)`;
  `qp_solve_quadprog()`'s `solution` stays unnamed, as quadprog's is.
- Decided 2026-12-27 (Stage 2), where the rules above were silent:
  `f` and the sides may also be a one-dimensional array or a matrix with
  one row or column, as `A %*% x0` gives; a classed vector (a factor, a
  `Date`, `integer64`) is refused, since it would arrive as its codes;
  `bl` or `bu` without rows of `A` to bound is refused rather than
  ignored; `lower > upper` is refused as `bl > bu` is, and so are a lower
  side of `Inf` and an upper side of `-Inf`, which no point meets. With
  `H = NULL`, `f`'s length is `n`.

## 7. Warm starts and models

`qp_model()` exists because repeated solves are where an active-set
method wins: after `qp_update()` changes `f` or the bounds, DAQP restarts
from the previous active set and usually needs a handful of iterations.

`qp_update()` calls `daqp_update_ldp()` with the mask of what changed,
as the Python and Julia interfaces do: `DAQP_UPDATE_v` for `f`,
`DAQP_UPDATE_d` for any bound vector, `DAQP_UPDATE_Rinv` for `H`,
`DAQP_UPDATE_M` for `A`. Changing `H` or `A` refactorises the working
set and is documented as the expensive case. In that case DAQP also
requires `DAQP_UPDATE_sense`, and keeps the previous active set only if
`qp->sense` *is* `work->sense` (`docs/docs/c.md`: "point the problem at
the workspace sense before updating"); a separate sense array replaces
the state. The model therefore sets `qp.sense = work.sense` once after
setup and never passes a separate sense array (D12).

Consequences, all documented:

- A row's equality status is fixed for the life of a model: an update
  that turns `bl[i] == bu[i]` into `bl[i] < bu[i]`, or the reverse, is
  a `zuqp_invalid_argument` ("rebuild the model"). Keeping the sense
  array stable is what makes the warm start valid.
- A model is never equality-reduced: DAQP's automatic reduction
  (`eq_reduction = 0`) applies only to solves that start from scratch,
  because warm solves are too short to recover its cost
  (`docs/docs/c.md`). `qp_solve()` gets the reduction through
  `DAQP_UPDATE_eliminate`; `qp_settings(eq_reduction = 1)` forces it on
  a model for callers who update rarely and solve from scratch.
- `H` and `A` must keep their dimensions; `qp_update()` checks before
  touching the workspace, so a failed update leaves the model solvable.
- `qp_update(H =)` on an LP model (`H = NULL` at creation) is refused
  before the workspace is touched: DAQP crashes there (D22).
- The binary set is fixed at creation: DAQP builds the branch-and-bound
  structure once at setup, and changing it by a sense update returned
  the relaxation as `optimal`. `qp_update()` may change the sides of
  binary bounds and rows only (D17). With `presolve = 1`, DAQP presolves
  a binary model again on every update (§15).
- An update DAQP refuses is redone before the next solve, so that solve
  reports on the updated problem; before v0.12.1 it returned `optimal`
  for the previous problem (D19).
- The active set is kept after every status: warm solves after
  `infeasible` and after iteration limits matched cold solves (D22).

**The model object** (D22). A model is a classed list around a bare
external pointer. In `qp_update()`, `NULL` means unchanged, and it
returns `invisible(m)`. Copies of a model share the workspace, which is
documented; 0.1.0 has no copy function. A model restored by `readRDS()`
or `load()` has a null pointer and raises `zuqp_invalid_model` (a
`zuqp_invalid_argument`), checked in C before any dereference. A model
created with `f = NULL` passes a zero vector to DAQP, so later `f`
updates take effect: a DAQP model set up with a null `f` ignores them.

Decided 2026-12-27 (Stage 4), each from what the stage's tests showed:

- A model's setup passes `setup_daqp_main()` no mask: not
  `DAQP_UPDATE_unconstrained`, whose check resets the working set when
  the unconstrained optimum is feasible, and not `DAQP_UPDATE_eliminate`,
  as above. `qp.sense` is zuqp's packed sense for the setup and
  `work.sense` from then on (D12).
- A setup DAQP finds infeasible (−1, as `0·x = 1`) still makes a model,
  as it is a status (D19): its solves report `infeasible`, and the next
  update sets it up again with the problem it now holds. Any other
  negative setup flag is a `zuqp_setup_error`, from `qp_model()` as from
  `qp_solve()`, and from the update that sets up a model again.
- zuqp's own refusals (dimensions, values, a changed equality status,
  `H` on an LP model) are all checked, in R or in C, before any of the
  model's arrays is written, so a refused `qp_update()` leaves the
  model exactly as it was. Once DAQP has the update, its flag decides:
  −1 is silent, and the solves report `infeasible`; another negative
  flag raises `zuqp_setup_error` after the model has taken the update,
  and its solves report that status until an update DAQP accepts.
- The model list holds only the pointer and `x`'s names. Dimensions,
  the LP flag and the equality pattern are read from C, so no copy of
  the list can disagree with the workspace.
- A solve's `setup_time` is 0, as `qp_model()` did the setup, unless
  the solve itself set up a model whose setup had failed.
- After `fork()` the child has its own copy of the model's memory, so
  its updates leave the parent's model as it was; there is no PID check,
  as a child's model is a working copy, not a stale handle. Windows has
  no `fork()`.
- Measured 2026-12-27, recorded rather than asserted: on random strictly
  convex problems with `n = 30`, 20 rows and 2 equalities, 20 problems
  of 10 updates each, a warm solve took on average 4.2 iterations
  against a cold solve's 26.2 after an update of `f`, 4.7 against 26.6
  for the rows' sides, 15.0 against 26.6 for the bounds, 10.3 against
  27.5 for `A` and 22.2 against 26.7 for `H`.

Typical loop:

```r
m <- qp_model(Sigma, -mu, A = matrix(1, 1, n), bl = 1, bu = 1,
              lower = rep(0, n), upper = rep(0.1, n))
for (t in seq_len(T)) {
  qp_update(m, f = -mu_t[t, ])
  w[t, ] <- qp_solve_model(m)$x
}
```

## 8. Numerical policy

- `H` is symmetrised (`(H + t(H)) / 2`) after a check that it was
  symmetric to `1e-10` relative; otherwise a `zuqp_invalid_argument`.
  Decided 2026-12-27 (Stage 2): "relative" is
  `max(abs(H - t(H))) <= 1e-10 * max(abs(H))`, the limit itself
  accepted, and an exactly symmetric `H` reaches DAQP untouched, so the
  common case is not rounded.
- Non-finite entries in `H`, `f` or `A` are errors; `±Inf` only in
  bounds; `NA` and `NaN` nowhere (D22).
- Positive semidefinite problems: DAQP's default `eps_prox = -1e-6`
  regularises a singular factorisation automatically, so zuqp has no
  retry of its own. It reports what happened (`regularised = TRUE`, from
  the eliminated problem's `n_prox` when elimination ran, D19) and
  never silently changes the problem. Exact regularisation of a
  branch and bound's binaries (below) changes only what DAQP is given:
  its term is 0 at every side a binary can take. With `eps_prox = 0` a singular
  `H` is DAQP's `nonconvex` status (the PSD stage confirms the flag).
  Measured 2026-12-27 (Stage 2): at v0.12.1 the factorisation that
  finds it runs in setup, so `qp_solve()` raises a `zuqp_setup_error`
  naming `nonconvex` (§10), not a status.
  Amended 2026-12-29 (zuqp#63): with `eps_prox` not 0 DAQP regularises
  an indefinite `H` too, and its proximal path solved one as
  `optimal`; Maros–Mészáros VALUES (smallest eigenvalue -1.27e-5) did
  so at the defaults. Whenever a solve takes the proximal path
  (`n_prox > 0`), zuqp tests `H` as DAQP was given it by a Cholesky
  with diagonal pivoting, to `1e-10` of `max|H_ij|` (`zqp_psd()`), and
  an indefinite `H` is a `zuqp_setup_error`. The test costs `n^3 / 3`
  operations and `n^2` doubles of R's memory, only on that path. VALUES
  is an expected failure of the CI tier.
- Exactness at the solution (D20). DAQP forms `x` from the dual, so an
  active bound is missed by up to 3.8e-12 (exact on 54 of 905 binding
  bounds in the expert's runs; quadprog on 220). zuqp therefore sets
  `x` exactly to the bound for every bound in DAQP's final working set
  ("snap"); this moves `x` by less than `primal_tol`, is documented, and
  does not change the problem. `active` is read from the same working
  set (D16).
- Accuracy on the proximal path (D20). The proximal stop test is
  absolute, so harder semidefinite problems missed 1e-9 by up to 9.5e-7
  at default settings, and tightening `eta_prox` produced false
  `unbounded` exits. The opt-in `qp_settings(polish = TRUE)` re-solves
  the free block of the final working set with the original `H`; with
  it the worst error was 4.4e-13 on 185 problems at four scales. It was
  tested on working sets of bounds only. zuactglm's inner problem uses
  the split form β = p − q with `qp_settings(primal_tol = 1e-12,
  polish = TRUE)`. Measured 2026-12-27 (Stage 5): on an LP the same test
  stops at a point that is not optimal once the costs are near `1e-6`,
  and at the first proximal step below `1e-7`, with exit flag 1
  (zuqp#31); polish cannot help, as the working set is wrong. D23, the
  next entry, is the remedy.
- Small costs (D23, zuqp#31). Decided 2026-12-27 by the maintainer, from
  the expert recommendation. DAQP stops its proximal iterations at
  `max|x - x_old| <= eta * eps` for an LP (`daqp_prox.c:211`). The
  automatic `eta` is scaled up for large costs but never down (lines 89
  to 101, `constants.h:27-28`), and a step moves `x` by about
  `eps * |f|`. So an LP with small costs is "optimal" at a point that is
  not. The expert's C sweep found 4,066 of 9,900 such solves at the
  defaults, from `max|f|` near 9.5e-3 down. It is reported upstream as
  darnstrom/daqp#313, and DAQP stays unpatched (D19). There are five
  remedies, all in `src/zqp_scale.c`: scaling for an LP, the tolerance
  for a QP (amended 2026-12-28, zuqp#42), scaling for a QP that DAQP
  would take as diagonal (amended 2026-12-28, zuqp#47), the proximal
  path for a boxed QP whose costs dwarf `H` (amended 2026-12-28,
  zuqp#50, zuqp#52), and the check for what is left.
  - **Scaling.** When `H` is `NULL` and `0 < max|f| < 1`, DAQP is given
    `f * 2^k`, where `k` puts `max|f| * 2^k` in [1, 2), from `frexp()`.
    `k` is at most 1023, since `2^1023` is the largest power of two a
    double holds. A power of two loses no bit, so `x` is unchanged.
    - The snap and polish see the scaled problem. Polish's tolerance had
      a floor of 1 (`zqp_polish.c:71`), which is absolute; since
      2026-12-29 (zuqp#66) its sign test has none.
    - The duals come back divided by `2^k`, and `abs_subopt` is
      multiplied by it, so every number reported or set is in the
      caller's units; DAQP is given no `fval_bound` (zuqp#59).
      `rel_subopt` is relative and stays as it is. `value` is computed from the caller's `f`.
    - Costs with `max|f| >= 1`, and `f = 0`, are untouched, to the bit.
    - A model scales again on each update of `f`, and its exponent and
      settings follow. A power of two does not move the optimal working
      set, so warm starts stand.
    - A branch and bound with `H = NULL` is scaled too, with its
      `abs_subopt`. Since 2026-12-29 (zuqp#65) so is one whose `H` has
      every entry 0, as an LP is. The knapsack reaches 309 in 43
      nodes at every scale tested, down to 1e-300.
    - A subnormal `max|f|` below `2^-1023` is scaled only to below 1:
      `2^-1074` becomes `2^-51`. DAQP's test then stops short again,
      and the check below catches it.
    - `qp_solve_quadprog()` reaches neither remedy. It factors `Dmat`,
      so `H` is positive definite, and it uses the default settings, so
      there are no proximal iterations.
  - **Tolerance** (zuqp#42). Decided 2026-12-28 by the maintainer, from
    the expert recommendation. For a QP DAQP stops at
    `max|x - x_old| <= eta / eps` (`daqp_prox.c:211`). A step moves `x`
    by about `eps` times the stationarity residual, so the stop bounds
    `|H x + f + A' lam|` by `eta`, in absolute terms, and the automatic
    `eta` is 1e-6 whatever the costs. With costs near 1e-6 that is as
    large as the costs. In the expert's sweep, 300 QPs with a singular
    `H` (`random_miqp()`, `set.seed(43)`, `n` from 4 to 8, the binaries
    dropped, costs times 1, 1e-3 and 1e-6 in turn), every solve was flag
    1 on the proximal path. At 1 and 1e-3 all 200 are right. At 1e-6, 33
    of 100 are wrong successes, up to 356% of the value off. The oracle
    certifies each optimum by the KKT system of its active set
    (residual within 1e-12 of its terms, the signs checked), because
    HiGHS's default regularisation was off by more than 1e-8 on 42 of
    those 100, and clarabel at its tightest on 11.
    - The check could not catch them. Their `rho` runs from 4.2e-9 to
      7.3e-6, and the right results' reaches 7.0e-7, so no threshold
      separates the two. A lower threshold, 1e-8, caught 125 of 183
      wrong successes over this sweep and a family below and lost 7
      right ones.
    - The rule (`zqp_form_eta()`). When `H` is given, the caller's
      `eta_prox` is automatic (negative) and `0 < max|f| < 1`, DAQP is
      given `eta = e * max(max|f|, 1e-10 * max|H_jj| * max(1, b))`.
      `e` is DAQP's own automatic value, 1e-6, or `0.1 * dual_tol` when
      `dual_tol` is not DAQP's default and that is smaller
      (`daqp_prox.c:89-101`). `b` is the largest finite size of a
      variable's bound. When the maximum is 1 or more, DAQP's automatic
      `eta` is no tighter, and it is left to DAQP.
    - The floor (`ZQP_ETA_FLOOR`, 1e-10) is the rounding of `H x`.
      Without it, `eta = 1e-6 * max|f|` ran to the iteration limit
      (10,000) once the costs were below about 1e-14 of `H x`; with the
      floor but not the bounds' factor it still did with the bounds
      times 1e4. With both, 40 problems at 8 scales from 1e-6 to 1e-300,
      the bounds times 1 and 1e4, had no wrong success and no iteration
      limit. At the smallest scales the stop then comes early and the
      check flags it: `optimal_inexact`, not a wrong point.
    - Only the proximal path reads `eta`. A positive definite QP, which
      DAQP solves in one pass, an LP, whose costs are scaled instead,
      and a QP with `max|f| >= 1` are solved as before, to the bit
      (2026-12-28: 200 positive definite QPs at costs times 1 to 1e-300,
      120 LPs at small costs and 100 semidefinite QPs with
      `max|f| >= 1`, through the build before and after, the same to
      the bit). An
      `eta_prox` the caller sets is used as it is.
    - A model forms `eta` again on each update of `f`, `H` or the
      bounds. DAQP reads it at each solve, so DAQP needs no update for
      it. A branch and bound's re-solved leaf forms its own, from the
      leaf (`zqp_fix_binaries()`). The branch and bound takes the `eta`
      of `f` as DAQP is given it, exact regularisation's linear part
      included.
    - Measured 2026-12-28, before and after. In the sweep above the 33
      wrong successes at costs times 1e-6, and the 1 within 2.8e-8, are
      right, so all 100 are; at 1 and 1e-3 nothing changes. Its largest
      `rho` at 1e-6 falls from 7.3e-6 to 6.7e-12, and its iterations
      from a median of 7 (16 at most) to 9 (25). On 60 more such QPs at
      nine cost scales from 1e-2 to 1e-300, `H` fixed, the wrong
      successes go from 25 (1e-6), 52 (1e-8, 1e-10) and 21 (1e-12) to
      none at any scale, with no iteration limit; with `H` and `f`
      scaled together, the 54 to 60 results without success at each
      scale from 1e-6 to 1e-10 are all right successes, and below that
      the 47 wrong at 1e-12 are zuqp#47's, before and after. The
      Maros–Mészáros CI tier is unchanged: 70 of 72 pass, with the 2
      expected failures, and every status, iteration count, objective
      error and KKT residual is the same; only VALUES, `max|f|` 0.98, is
      a QP on the proximal path with costs below 1. The 300 MIQPs of
      #40's sweep are unchanged: the same successes and the 1 wrong. The
      Klee–Minty grid of the re-solve (below) goes from 85 successes to
      103. In the suite, three tests that relied on DAQP's absolute stop
      now set `eta_prox = 1e-6` (`test-small-costs.R`'s check of a
      semidefinite QP, `test-binary-check.R`'s failed re-solve, and
      `test-semidefinite.R`'s case for polish).
    - Cost: at `n` from 20 to 200 (`H` of rank `n / 2`, `n / 4` rows, 10
      problems each), DAQP's solve time is unchanged at costs times 1
      (the same iterations), 1.0 to 1.15 times at 1e-3, 1.31 to 1.69
      times at 1e-6 and 12 to 41 times at 1e-9, in the median, where the
      build before was wrong on 6 to 9 of each 10; one solve of 10 at
      `n = 200` and 1e-9 now stops at the iteration limit, without success,
      606 times as long. The extra time is convergence, not the
      tolerance: a factor of 1e-4 or 1e-5 instead of 1e-6 costs the
      same.
    - What it misses: costs of order 1 in `H`'s range and small in its
      null space. `max|f|` is then 1 or more, so neither scaling nor the
      tolerance applies, and DAQP's absolute stop leaves `x` off in the
      null space's directions. In 60 such problems (the range part of
      size 5, the null-space part `5 s`), at `s = 1e-8` 23 successes have
      `x` more than 1e-6 off, up to 121%, the value right to 1.1e-7 of
      itself and `rho` at most 1.0e-8, below the check. The value is
      right to the size of the null-space part, which is what `x` there
      is worth.
    - An `H` whose off-diagonal entries are all at most DAQP's
      `zero_tol` (1e-11) is a separate failure: DAQP takes it as
      diagonal. The next remedy, Diagonal, is for it.
    - Upstream: the QP half of darnstrom/daqp#313, with this sweep and
      a reproducer in C, in a comment of 2026-12-28
      (<https://github.com/darnstrom/daqp/issues/313#issuecomment-8156536577>).
  - **Diagonal** (zuqp#47). Decided 2026-12-28 by the maintainer, from
    the expert recommendation, with the rule narrowed on measurement
    (below). DAQP takes `H` as diagonal when every off-diagonal entry is
    at most `zero_tol` (1e-11) in size (`utils.c:420` at v0.12.1), an
    absolute test, and then drops those entries. It solves another
    problem, on its diagonal path, which has no proximal iterations, so
    the check never runs. `H = [[2, 1], [1, 2]] * 1e-11`,
    `f = -(1, 1) * 1e-11` in the box `[-10, 10]^2` came back
    `"optimal"` at (0.5, 0.5), where the optimum is (1/3, 1/3).
    - The rule (`objective_exponent()`). For a QP whose off-diagonal
      entries are all at most `settings$zero_tol` in size, one of them
      not 0, and whose entries of `H` and `f` are all below 1 in size,
      DAQP is given `H * 2^k` and `f * 2^k`, where `k` puts the larger
      of `max|H_ij|` and `max|f|` in [1, 2), from `frexp()`, and is at
      most 1023, as for an LP. `f` is the costs as formed, exact
      regularisation's linear part included, and `H` holds its
      diagonal. `abs_subopt` and exact regularisation's constant (DAQP's
      `fval_offset`, zuqp#58) are multiplied by `2^k`; `value` is computed from
      the caller's `H` and `f`, and the duals are divided by `2^k`,
      exactly. The snap, polish and the check see the scaled problem, as
      for an LP. `eta` is formed from the scaled costs.
    - Why the costs bound `k`. The expert's rule put `max|H_ij|` alone in
      [1, 2), with `k` capped only to keep `f` finite. On hscale.R's
      family of a positive definite `H` times `s` and costs of order 1
      (`pd_H`, 40 problems), that took `f` to 1e15 times `H` at
      `s = 1e-15`, where DAQP's factor of `H` returned points off the
      constraints by order 1 as `"optimal"`: 11 right results became
      such successes and 1 lost its success, against 2 the other way
      (28 right and 12 off the constraints before, 18 and 20 after),
      though at `s = 1e-12` it fixed 3 (37 right, 2 wrong
      and 1 off before, 40 right after). With the costs in the bound, a
      problem with `max|f| >= 1` is not scaled at all, so that family
      is solved as before, to the bit, both ways. The two families the
      remedy is for, `H` and `f` small together, are unchanged by the
      choice: every result is right under either rule.
    - Left as it was, to the bit: an exactly diagonal `H`, which DAQP's
      diagonal path solves relative to its scale; an `H` with an
      off-diagonal entry above `zero_tol`; and an objective with an
      entry of 1 or more in size, where what DAQP drops is at most
      `zero_tol` of it. 2026-12-28, through the build before and after:
      670 problems (200 positive definite QPs and 100 semidefinite ones
      at costs times 1 to 1e-300, 120 LPs, 100 QPs with `H` and `f` times
      1e-3 to 1e-8, 50 exactly diagonal `H` at 1e-12 and 100 MIQPs) and
      540 warm solves of 60 models after random updates, the same to the
      bit; none of them took the new path.
    - A model holds `H` and `f` as DAQP has them. An update of `f`, `H`
      or the bounds first divides them by `2^k`
      (`zqp_unscale_objective()`), exactly, writes the caller's values
      and forms them again, so `k` follows; when it changes, DAQP
      factors `H` again. A branch and bound is scaled with its pruning
      settings, and the re-solved leaf takes the same `k`, its costs
      scaled into an array of its own under exact regularisation.
    - Measured 2026-12-28, before and after, at `s` from 1 to 1e-100
      against optima certified by the KKT system of their active sets
      (hscale.R's families, 40 problems each, the build with the
      tolerance as "before"). In `pd_Hf` (positive definite `H`, `H`
      and `f` times `s`) the wrong successes were 38 at 1e-12, 11 at 1e-15, 2 at
      1e-20 and 1 at 1e-100; in `semi_Hf` (semidefinite `H`) 2 at 1e-11,
      35 at 1e-12, 20 at 1e-15, 1 at 1e-20 and 5 at 1e-100. After, all
      40 of each family are right at every scale, and every solve was a
      success both before and after. `semi_Hf`'s median iterations at
      1e-12 and below go from 5 to 12.5. `pd_H` gives the same `x` and
      status in all 320 solves, to the bit.
    - What it misses. A QP with costs of order 1 and a tiny `H`
      (`pd_H` above) is not reached: at `s = 1e-12`, 2 wrong successes
      and 1 off the constraints of 40, and at 1e-15, 12 off the
      constraints. There `H` is 1e12 times smaller than `f`, and scaling
      it up only made DAQP's factor worse. Corrected 2026-12-28
      (zuqp#50): this entry said that such a QP goes down DAQP's
      diagonal path, and that is not the cause. At `s = 1e-10`, where
      `H`'s off-diagonal entries are above `zero_tol` and DAQP factors
      it by Cholesky, 3 were wrong successes and 7 off their constraints
      (`n_prox` 0 in each). The cause is cancellation in DAQP's LDP when
      the costs dwarf `H`, whichever factor it takes; Proximal, the next
      remedy, is for it, and with it all 40 are right at every scale.
      An `H` whose largest entry is 1 or more but which has a pivot at
      or below `zero_tol` is not reached either.
    - A relative diagonal test in DAQP would not be enough. DAQP's
      Cholesky factor also refuses a pivot at or below `zero_tol` in
      absolute terms (`utils.c:49`, `if(pivot <= zero_tol) return 0;`),
      and then takes the proximal path. With the diagonal test made
      relative, the repro at `1e-11` is solved, but at `1e-12` it came
      back at (1e-6, 1e-6). Scaling the objective into [1, 2) passes
      both tests.
    - Upstream: darnstrom/daqp#318, with the 2x2 repro in C and a
      relative test suggested
      (<https://github.com/darnstrom/daqp/issues/318>).
  - **Proximal** (zuqp#50, zuqp#52). Decided 2026-12-28 by the
    maintainer, from the expert recommendation. A QP whose costs dwarf
    its curvature over its box is all but an LP to DAQP, which still
    solves it through the LDP of its factor: `x` comes from subtracting
    numbers of size `max|f| / H` from each other. With
    `kappa = max|f_j| / (max|H_jj| * max(1, b))`, `b` the largest size
    of a bound, `x` loses about `1e-14 * kappa` (the expert's `pd_H`
    family at `s` from 1e-6 to 1e-9: 3.2e-9 at 1e-6, where `kappa` is at
    most 8.7e5), and DAQP returned points off their constraints, or not
    optimal, with flag 1 and `n_prox` 0, so the check never ran. This
    happens on its Cholesky path as on its diagonal one (Diagonal's
    "What it misses", above).
    - The rule (`zqp_form_prox()`). When `H` is given, the caller's
      `eps_prox` is automatic (negative), every variable has two finite
      bounds and `kappa > theta = 1e7` (`ZQP_PROX_RATIO`), DAQP is given
      `eps_prox` made positive, `1e-6` by default. A positive `eps_prox`
      regularises every direction (`utils.c:395`), so DAQP solves the
      problem by proximal-point iterations on a factor of `H + eps I`,
      which is well conditioned, and D23's check covers the result
      (`n_prox > 0`). `f` and `H` are read as DAQP is given them, exact
      regularisation's terms included; Diagonal's scaling multiplies
      both by `2^k` and leaves `kappa` as it is. `zqp_form_costs()`
      calls it last, on both of its paths.
    - Why boxed: `x`'s scale is the box's. A variable without two finite
      bounds has none to give `kappa`, and proximal steps of size about
      `max|f| / eps` need not reach it.
    - Why binaries are included (zuqp#52). A binary's sides are finite,
      so a branch and bound of such a QP is boxed, and it was wrong in
      the same way: 30 random MIQPs (1 to 3 binaries, `H` times `s`,
      costs of order 1, `set.seed(17)`) against enumeration with
      certified leaves were 30 wrong successes of 30 at `s = 1e-9`, 30 at
      1e-10 and 29 at 1e-12, errors up to 1.7e-3, none of them reaching
      the re-solve (`n_prox` 0). Under the rule the branch and bound is
      on the proximal path, its incumbent's leaf is re-solved (D18 as
      amended), and the leaf forms its own `eps_prox`
      (`zqp_fix_binaries()`): 30 right at 1e-9 and 1e-10, and 29 right and
      1 `optimal_inexact` at 1e-12 on macOS arm64; under Linux gcc at
      `-O0` that one is a right success too.
    - Why `theta = 1e7`. Forcing the proximal path at every `kappa`
      made right results near ones on a mixed family (30 problems: `f_1`
      of order 1, the other costs times `0.1 s` and `H` times `s`, `s`
      from 1e-6 to 1e-12). Over 400 solves, `pd_H` at seven scales from
      1e-3 to 1e-9 and that family, the 42 bad successes before go at
      every `theta` from 1e4 to 1e8, and the right results lost are 19 at
      1e4, 13 at 1e5, 7 at 1e6 and none at 1e7 or 1e8. Of the 14 near
      results before, 1 is left at 1e7 and 8 at 1e8. The smallest
      `kappa` of a bad success before the rule was 1.1e8, and the
      largest of a boxed problem in the Maros–Mészáros CI tier is 64
      (HS118).
    - Left as it was, to the bit: an LP, which is on the proximal path
      already; an `eps_prox` the caller set, positive or 0; a QP with a
      variable without two finite bounds; and `kappa` at or below 1e7.
      2026-12-28, through the build before and after: the 670 problems
      and the 540 warm solves of Diagonal's comparison; zuqp#40's 300
      MIQPs and their 300 continuous versions, the 180 Klee–Minty cases
      and 150 MILPs with their 150 LPs (1,080 results); `pd_Hf` and
      `semi_Hf` at every scale; and the Maros–Mészáros CI tier, 72 of 72.
      None of them took the new path.
    - `regularised` is `TRUE` for a problem the rule takes, as DAQP's
      `n_prox` is `n`.
    - A model forms `eps_prox` again on each update of `f`, `H` or the
      bounds. When it changes, DAQP factors `H` again
      (`DAQP_UPDATE_Rinv`), whose regularisation reads it. In 40 models
      of `pd_H` at 1e-12 through 8 updates each that cross the rule both
      ways, warm and cold differed on 14 of 360 solves before and on none
      after.
    - Measured 2026-12-28, before and after, against optima certified by
      the KKT system of their active sets. `pd_H` (hscale.R, 40
      problems): before, 26 right, 3 wrong, 4 near and 7 off the
      constraints at `s = 1e-10`, 37, 1, 0, 2 at 1e-11, 37, 2, 0, 1 at
      1e-12, 28 right and 12 off at 1e-15, 4 successes at 1e-20 all off
      the constraints, and every one of 1e-100 called infeasible; after,
      all 40 right at every scale from 1 to 1e-100, `x` within 6.1e-14.
      Over 720 problems (`pd_H` at 8 scales, 5 scales between 1e-3 and
      1e-9, and the mixed family), bad successes go from 74 to 0, and no
      right value is lost. Median iterations at 1e-10 go from 9.5 to 10.5.
      The median solve of a binary twin at 1e-10 takes 175 µs, not 150; a
      `pd_H` QP at 1e-12, 50 µs either way.
    - What it misses: `x` in flat directions. The proximal stop
      (`daqp_prox.c:211`, `tol_stat = eta / eps`) gives a point whose
      stationarity is within `eta` relative to `eps`, and in a direction
      whose curvature is far below `eps` (1e-6), `x` is ill-resolved
      while the value is right. `pd_H`'s optima are vertices, so `x` is
      exact there; the mixed family above has flat free directions. At
      `theta = 1e7`, `x` is more than 1e-6 off on 23 of its 120 solves
      where it was within 1e-6 before (15 at `s = 1e-8`, 8 at 1e-10), up
      to 0.69, the value right in each. Polish does not recover it (27 to
      16 off at 1e-8).
    - Rejected: solving on DAQP's usual path first and switching only
      when the KKT check fails. It left 8 such `x` off rather than 23,
      at the cost of a second solve.
    - DAQP stays unpatched (D19); this is not yet reported upstream.
  - **The check.** When DAQP returns flag 1 from proximal iterations
    (`n_prox > 0`) without binary constraints, zuqp computes `rho`. It
    is the largest entry of `H x + f + lam_b + A' lam_r` over the
    largest term it sums: every `|H_ij x_j|`, `|f_j|`, `|lam_j|` and
    `|A_ij lam_i|`. It is 0 when every term is 0, and a non-finite
    entry fails.
    - Amended 2026-12-29 (zuqp#62): it is 0, too, when `f` and every
      `H_ij x_j` are 0. The objective is then 0 at `x`, its minimum for
      a semidefinite `H`, and the multipliers, which are all the scale
      had left, are what DAQP's working set left. A model updated to
      `f = 0` was `optimal_inexact` at its optimum, with `rho` 1.
    - `rho` is taken after the snap and polish, on the problem DAQP
      solved. It is scale-free, so scaling does not change it.
    - Above `1e-4` the status is `optimal_inexact`, `code` stays 1,
      and `success` is `FALSE` (D18). `x` is reported, and `duals` and
      `active` are `NA` (D16).
    - DAQP zeroes a wrong-signed multiplier (D16), so a wrong working
      set shows as stationarity. No separate sign test is needed.
    - The scale counts each term of `H x`, not the row sums. TAME, in
      the CRAN tier, has `x` in `H`'s null space, where `H x` is
      rounding noise. Row sums put its `rho` at 1.0, and a mutant that
      uses them fails `test-maros-meszaros.R`.
    - A branch and bound is not checked. Its multipliers are the last
      node's (D16), and a mutant that checks them fails `test-binary.R`.
      Its incumbent's leaf is re-solved and checked instead (D18 as
      amended, below).
  - **The threshold, 1e-4,** measured 2026-12-27, before the
    tolerance; measured again 2026-12-28 with it (zuqp#42) where noted.
    - DAQP's absolute test bounds the stationarity error near
      `eta = 1e-6`. So `rho > 1e-4` needs the largest term below about
      1e-2, and a problem of order 1 cannot be flagged. Since the
      tolerance, that holds for an LP and for a QP with `max|f| >= 1`;
      below, a QP's `eta` is relative to its costs.
    - Correct results: the suite's largest `rho` was 3.51e-5, on
      `test-semidefinite.R`'s unpolished split-form inner cases at scale
      1e-3; with the tolerance their largest is 2.3e-9, and the
      suite's, apart from the tests that set `eta_prox = 1e-6`, is
      2.5e-7, on `test-semidefinite.R`'s forced `eps_prox` with costs of
      order 1. The CRAN tier's is 2.1e-10. The CI tier's 48 proximal solves
      reach 4.6e-7; on macOS arm64, 70 of its 72 pass with the 2
      expected failures (QCAPRI, QFORPLAN) and no other. The sweep
      below, with scaling, reaches 6.5e-13 over its 9,900 solves.
    - Wrong results: an R port of the expert's sweep, 300 LPs with a
      planted unique optimum at 33 scales, has 4,180 wrong `x` without
      scaling. All have `rho >= 1.36e-4`. With `H = diag(s, 0, ...)`,
      4,076 solves miss clarabel's objective by more than 1e-6. Their
      `rho` is at least 9.23e-5, and 4,075 are flagged; the one missed
      is off by 1.02e-6. With `H = diag(1, 0, ...)`, all 71 wrong ones
      are flagged (`rho >= 2.64e-4`). A threshold of 1e-3 would miss
      some of them, down to 8.63e-4.
    - Flagged though the objective is right: 568 and 63 of those QP
      solves, at scales of 5.6e-3 and below. Their duals do not certify
      the point, so they lose success. That is what is known about them.
    - Not flagged: the unpolished inner cases at 1e-3, whose `beta` was
      up to 1.1e-5 off and which D20 documents as inexact. A threshold
      of 1e-5 would have flagged them. With the tolerance `beta` is
      within 1.1e-9 (`rho` at most 2.3e-9), so the test of why polish
      exists sets `eta_prox = 1e-6`, DAQP's absolute value.
    - The QP counts above (`H = diag(s, 0, ...)` and `diag(1, 0, ...)`)
      were taken with DAQP's automatic `eta` and were not measured
      again.
  - **Withdrawn:** #31 suggested `qp_settings(eta_prox = 1e-12)`. It
    fails with costs of 1e-12, and on the n = 7 cube at scale 100 it
    stops at the iteration limit.
- An unbounded LP returns `unbounded`. Measured 2026-12-27 (Stage 5):
  after three iterations, not one, on `min -x1` s.t. `x1 - x2 <= 1`,
  `x >= 0`, with `x` `NA`.
- The DAQP retry, decided 2026-12-29 by the maintainer, from the expert
  recommendation on zuqp#56 and zuqp#61. DAQP v0.12.1 reports a boxed
  problem `unbounded` (-3) when `H` is semidefinite and a variable
  without curvature is fixed (`lower == upper`), or blocked after a
  model's bounds update, with a cost that pushes it off its side, and
  `f` is 0 on the curved directions. Its proximal step takes the
  variable's direction for one nothing blocks. `qp_solve(diag(c(0, 1)),
  c(-0.3, 0), lower = c(1, -3), upper = c(1, 3))` was `unbounded`, with
  optimum `(1, 0)`; a branch and bound's re-solved leaf takes exactly
  that shape (§8's re-solve check), and over 1,500 random models with
  one bounds update, 104 to 188 were `unbounded` for `diag(0, 1, ...)`.
  - Every solve, `zqp_run_once()`, `zqp_run_leaves()` and
    `zqp_model_solve()`, goes through `zqp_daqp_solve()`. When DAQP
    returns `unbounded`, it calls `daqp_solve()` once more, from the
    first solve's iterate, so that its proximal centre is on the face,
    and that solve finishes. `iterations`, `nodes` and the time are
    both solves'.
  - A problem that is unbounded is so again, at the cost of a second
    solve: the LP above reports 3 iterations, against 2 before
    (measured 2026-12-29).
  - Rejected: refusing `unbounded` for a problem whose every variable is
    boxed. It names the wrong status but finds no point; the retry finds
    the optimum.
  - DAQP stays unpatched (D19). The report for upstream is drafted, not
    filed.
  - Measured 2026-12-29 on macOS arm64: of the 4,332 results of the
    expert's corpus, 12 change, all in the equality-row tier and all to
    `optimal` with `success`: 11 from `optimal_inexact` (the gap floor
    and the `f = 0` rule, below) and 1 from `unbounded`. The
    Maros–Mészáros tier's time is unchanged within noise (19.6 to
    21.4 s, against 19.6 to 19.9 s, two runs each).
- The review's objective, bounds and checks, decided 2026-12-29 by the
  maintainer, from the expert recommendations on zuqp#58 to zuqp#68.
  - **The regularisation's constant (zuqp#58).** Under exact
    regularisation DAQP's objective is the caller's less
    `sum delta l_i u_i / 2`, 0 only for sides {0, 1}, and its branch and
    bound pruned with `abs_subopt + rel_subopt |J|` on that objective, so
    incumbents past the caller's allowance were `optimal`: -2.7 for a
    knapsack on {100, 101} whose optimum is -6.3 at `rel_subopt = 0.01`.
    The constant, times `2^f_exp`, is now set as the workspace's
    `fval_offset` before every solve (`zqp_daqp_solve()`, in
    `zqp_run_once()`, `zqp_run_leaves()` and `zqp_model_solve()`;
    setup zeroes it, `api.c:430`). `bnb.c`'s `daqp_bnb_offset()`
    subtracts it wherever the tree reads `J`. It is a public field of
    DAQP's workspace, not a patch (D19). `rel_subopt` is relative to the
    incumbent's `|J|` in the caller's terms.
  - **`fval_bound` (zuqp#59).** DAQP compares it with its own
    objective, `J + f'H^-1 f / 2` for a QP or the proximal subproblem's
    (`daqp.c:13,37`), not `J`, so a feasible problem below the bound was
    `infeasible`, and the default `1e30` was a real bound once that
    constant passed it (`x = 2e15` with `H = 1`). DAQP is now given
    `+Inf`, and `zqp_result()` checks the caller's `J` at the point
    reported: above the bound the result is `infeasible`, `code` -1,
    `x` `NA` and `success = FALSE`; at the bound it stands. The default
    is `Inf`.
    - Tradeoff: the bound no longer prunes a branch and bound, so it no
      longer saves nodes. With `abs_subopt` or `rel_subopt` above 0, an
      incumbent within them of an optimum below the bound, but itself
      above it, is `infeasible`.
  - **Feasibility (zuqp#60).** DAQP's proximal stop is a step test, and
    with costs that dwarf `H` it stopped at points that broke a row by
    far more than `primal_tol`, as `optimal`. Every success (flag 1 or
    2, without binaries, and each leaf of the re-solve and the one-flip
    check) is now checked: the largest violation of a bound or row, over
    the largest of 1, every finite side and every row's value (the
    tests' `kkt_residuals()` scale), above `primal_tol` is
    `optimal_inexact` (`zqp_primal_violation()`). And a proximal path
    zuqp chose itself, `eps_prox` made positive (D23's Proximal), is
    always polished.
  - **An `H` of zeros (zuqp#65)** is scaled as an LP: `cost_exponent()`
    treats it as `H = NULL`. A mixed-integer LP with costs near `1e-6`
    given as `matrix(0, n, n)` was `optimal` at -1.03e-6, 13% off its
    optimum -1.19e-6.
  - **Polish's sign test (zuqp#66)** is `1e-9` times the largest term the
    gradient sums, every `|H_ij x_j|`, `|f_j|`, `|lam_j|` and
    `|A_ij lam_i|`, without the floor of 1 or of `dual_tol`. At costs of
    `1e-16` a multiplier of the wrong sign passed, and polish moved the
    point to a vertex that is not optimal.
  - **An LP's check per variable (zuqp#67).** D23's `rho` is relative
    to the largest term of the problem, so a cost of `1e-6` beside one of
    1 could stop on the wrong side and pass. For an LP `rho` is now the
    largest `|g_j|` over the largest term of variable `j`'s own row,
    floored at `1e-11` of the problem's largest term. A QP keeps the
    global scale. Limit: against the floor, a variable whose terms are
    below `ZQP_KKT_TOL` times `1e-11`, `1e-15` of the largest term, passes
    whatever its residual, so such a cost is not certified (§11).
  - **The regularisation's cap (zuqp#68).** `delta` is `H`'s largest
    diagonal entry, and `delta (l + u) / 2` in `f` swallowed a binary's
    own cost once `delta` was about `2^53` times it (`diag(1e17, 0)`).
    In a one-shot solve `delta_j` is capped at
    `2^26 |f_j| / |(l_j + u_j) / 2|`, and a binary whose cap is below
    `1e-8` is not regularised (`zqp_cap_regularisation()`). A model is
    not capped: a later `f` would need a larger `delta`, and so a new
    factor. That is a recorded limit (§11).
- `eps_prox`'s three meanings, measured 2026-12-27 (Stage 5): negative
  regularises a singular `H` only (`regularised` is `FALSE` for a
  positive definite one); positive regularises every solve, a positive
  definite `H` included, and then stops on the same absolute test (2.5e-7
  off on a one-dimensional singular problem); `0` regularises nothing,
  and a singular `H` is a `zuqp_setup_error` (`nonconvex`). Since
  2026-12-28 (zuqp#50) zuqp makes a negative one positive for a boxed QP
  whose costs dwarf `H` (D23's Proximal, above). An LP is
  solved by proximal-point iterations whatever `eps_prox` is, `0`
  included: `setup_daqp_ldp()` marks every direction proximal.
- Polish, decided 2026-12-27 (Stage 5). It solves the KKT system of
  DAQP's final working set, the free variables and the active rows'
  multipliers, with every active bound at its side, as a correction to
  DAQP's point, by LU with complete pivoting (`src/zqp_polish.c`, plain
  C): a singular block, as the split form's `[K -K; -K K]` always is,
  keeps DAQP's values in the directions without a pivot (a pivot at
  most `1e-12` of the first is none). One correction step solves the
  linear system up to rounding: three more steps of refinement, tried
  first, changed no test's outcome and no Hilbert system's error up to
  `n = 12`, so there are none. The bounds'
  multipliers come from stationarity. The polished point is kept only if
  its scaled KKT residual is no larger than DAQP's, it is feasible to
  within `primal_tol` (or no less feasible than DAQP's), and every
  inequality's multiplier has its side's sign to `1e-9` of the
  gradient's scale (the largest term the gradient sums, and 1; at least
  `dual_tol`); otherwise the result is DAQP's, snapped. Where DAQP's
  point is already exact to rounding, as on the published LPs, which of
  the two is kept turns on the last bit and differs between platforms. Both tolerances
  are straddled in `test-semidefinite.R`. A working
  set that holds an infinite side is not polished at all. It runs only
  on a success without binaries, after the snap; each of the four checks
  has a made-up outcome that it alone refuses. Measured on zuactglm's
  five inner cases in the bounds form at scales `1e-3`, 1 and `1e3`:
  coefficients to `1e-9` and the zero and bound patterns exact, where
  without polish the worst error at `1e-3` is above `1e-9`. With the box
  as rows of `A` the coefficients meet `1e-9` too, but the patterns are
  not exact, since rows are not snapped; and where the working set's
  matrix is rank-deficient and degenerate (case 3 at scale `1e6`, three
  bounds and a row) polish declines and DAQP's point, already within
  `1e-9`, stands.
- After a branch and bound, decided 2026-12-27 (Stage 5): bnb.c leaves
  only the equalities in the working set, not the incumbent's, so the
  snap above does nothing for the binaries. zuqp sets each binary bound
  within `primal_tol` of one of its sides to that side; DAQP's binaries
  were off by up to 1e-10 on the knapsack and 1e-15 on random MIQPs.
  Binary rows are not moved, as `x` would have to move to meet them.
- Branch and bound on the proximal path (D18 as amended, zuqp#35 and
  zuqp#37). Decided 2026-12-28 by the maintainer, from the expert
  recommendation. With a singular `H` or an LP, DAQP's branch and
  bound regularises the problem once, with fixed weights, and branches
  on that problem (`daqp_bnb_prox()`, `daqp_prox.c:593-656`). Its
  incumbent is the regularised problem's optimum, not the caller's.
  The weight is `1/w^2` for a box of width `w` and 1 for a direction
  with no finite bound (`prox_weight()`, lines 483 to 486), and each
  end of it goes wrong.
  - The unit weight biases the incumbent where the costs are small
    next to it (#35). In the expert's sweep, flag 1 or 4 came with
    incumbents up to 8.8e-6 of the objective's terms above the
    enumerated optimum, and with wrong binaries, all with
    `success = TRUE`.
  - A wide box's weight is tiny, 3.2e-20 at `w = 1e7`. "Weigh" mode
    then normalises the rows (`prox_rescale()`, lines 491 to 524), and
    the scaling of the box's bound and of its row is 1.78e-10. A
    violation of 1,833 passes `primal_tol` in the normalised space
    (#37). This was measured on DAQP alone, through `daqp_quadprog()`,
    so neither the snap nor polish is involved; the root node is
    integer-feasible. At `b3 = 1e6` the binary came back at -1.77 on
    its active lower bound, the active-residual amplification that
    `auxiliary.c:852-856` describes.

  DAQP stays unpatched (D19). There are two remedies, in
  `src/zqp_scale.c` and `src/zqp_result.c`.
  - **Exact regularisation.** A binary bound `i` whose row and column
    of `H` are zero gets the term `delta/2 (x_i - l_i)(x_i - u_i)`.
    The term is 0 at both sides, so wherever the binary may be, the
    objective is the caller's. DAQP is given `delta` on that diagonal,
    `f_i - delta (l_i + u_i) / 2`, and the constant
    `sum delta l_i u_i / 2` as its workspace's `fval_offset` (zuqp#58,
    below), so that DAQP's objective is the caller's again wherever its
    branch and bound reads it.
    - "No curvature" is exact: every entry of the row and the column is
      0. A binary that `H` couples to anything, by however little,
      keeps its row. Binary rows of `A` are not regularised; the
      re-solve covers them.
    - `delta` is `H`'s largest diagonal entry. Any `delta > 0` is
      exact. It has to be large enough that DAQP's factorisation does
      not take the new pivot for singular, and it scales with `H` and
      `f` scaled together. A larger one weakens the relaxation: the
      term is `-delta (u - l)^2 / 8` at the midpoint, so each node's
      bound is lower and the tree larger. With `delta` at 0.01, 1, 100
      and 1e4 times the largest diagonal entry, 120 indicator problems
      took 522, 793, 1,091 and 1,138 nodes, all right, and the 60
      Klee–Minty cases with `H = diag(0, 1, 0)` had 18, 21, 20 and 19
      successes, with 2, 1, 1 and 0 cycling. The largest diagonal entry
      gives the most successes at a middling cost.
    - Nothing is done without binaries, for an LP (`H = NULL`), or
      when no diagonal entry of `H` is above 0.
    - `value` is the caller's objective, without the term, and so is
      the re-solve's. `regularised` reads DAQP's `n_prox`, so it is
      `FALSE` once the term has made `H` positive definite, as it does
      for indicators whose other block is.
    - A model forms `f` and the constant again when `f` or a binary's
      sides change, and regularises again when `H` does.
    - Evidence: 240 random MIQPs whose 3 binaries are indicators with no
      curvature, at cost scales 1 to 1e-6. Without it, 10 of the 235
      with a feasible assignment were wrong successes, up to 316% off;
      with it, all 235 are right, by flag 1 without the proximal path.
  - **The re-solve check.** After a branch and bound on the proximal
    path (`n_prox > 0`) that ends with flag 1 or 4, zuqp fixes each
    binary bound and row at the incumbent's side: the nearer, and the
    lower on a tie. It solves that leaf with the caller's `H` and `f`
    as a continuous problem, in a workspace of its own
    (`zqp_run_once()`), with the snap, polish when asked and D23's
    check at `1e-8` rather than `1e-4` (`ZQP_BNB_TOL`, zuqp#40). A leaf
    solved off the proximal path has no `rho` and passes, as D23
    checks only that path. A model's workspace is not touched, so its
    warm starts stand.
    - When the re-solve passes, its point is the one reported, and
      `value` is at that point. `fval_bound`, `abs_subopt`, `nodes`
      and the tree are DAQP's.
    - The result is `optimal_inexact` with `success = FALSE` when the
      re-solve fails (no optimum, or D23's check at `1e-8` fails), or when it
      beats DAQP's incumbent by more than 1e-8 of the objective's
      terms: `(J(x_bnb) - J(x_re)) / max(T(x_bnb), T(x_re), B) > 1e-8`,
      with `T(x) = sum |f_j x_j| + sum |H_ij x_i x_j| / 2`, both in the
      caller's terms. `code` stays DAQP's. When the re-solve fails, DAQP's
      point is kept.
    - The floor `B` (amended 2026-12-29, zuqp#69) is
      `sum |f_j| min(1, max(|l_j|, |u_j|))` over the variables with two
      finite bounds. At an optimum at the origin both points' terms are
      0, the re-solve's rounding (1e-14) was the whole scale, and its sign
      decided the success: `f = c(-5, 100)` failed where `c(-5, 60)`
      passed. The `min(1, ...)` keeps a wide box from hiding a real gap.
    - The check is one-sided. An incumbent below its leaf, which can only be
      infeasible, passes, and the leaf's feasible point is reported.
    - Cost: at `n = 20` with 4 binaries, `H` of rank 10 and 6 rows, a
      solve took 0.225 ms before and 0.252 ms after, the median of 20
      problems (the added 0.019 to 0.032 ms each).
  - **The threshold, 1e-8,** measured 2026-12-28.
    - Correct results: the suite's largest gap outside
      `test-binary-check.R` is 8.0e-11 (`test-binary.R`). 150 random
      MILPs at cost scales 1, 1e-3 and 1e-6 reach 7.0e-10. In the
      expert's sweep, 300 random MIQPs with a rank-deficient `H` at the
      same scales, no right result has a gap or an error of DAQP's own
      above 1.4e-9 of the terms.
    - Wrong results: all 28 incumbents of that sweep that are flagged
      were off. DAQP's own value is 4.4e-8 to 8.8e-6 of the terms above
      the enumerated optimum, which is 1.8% of the value or more. So
      the threshold sits between 1.4e-9 and 4.4e-8.
    - Flagged though the point is right: 5 of those 28. The leaf's point
      is the optimum, but nothing certifies the binaries.
    - No gap below -1e-8 appears in the suite outside
      `test-binary-check.R`, the MILPs or that sweep: their smallest
      are -7.6e-11, -5.6e-10 and -1.0e-9.
    - The suite's statuses: 1,391 solves in 12 files, `test-binary.R`,
      `test-semidefinite.R`, `test-small-costs.R` and
      `test-maros-meszaros.R` among them, have the same status and
      success before and after. Nine values move, by 2.4e-10 relative
      at most: the leaf's optimum in place of the incumbent. The
      Maros–Mészáros problems have no binaries, so neither remedy runs on them.
  - **The leaf's check, 1e-8,** decided 2026-12-28 by the maintainer,
    from the expert recommendation on zuqp#40. The re-solve's point is
    the one reported and its gap is compared at `1e-8`, so the leaf
    must be solved to that too. At `1e-4` two leaves of the sweep
    above were not: cases 194 and 68, at costs times 1e-6, whose
    re-solves stopped on the proximal path at `rho` 6.4e-8 and 3.4e-7
    and were reported with success, 16% and 96% of the value off.
    Case 194's binaries are right; 68's are wrong as well.
    - Correct results: the largest `rho` of a right re-solve is 2.2e-9
      in that sweep, 1.0e-11 on the Klee–Minty grid below and 5.7e-15
      over 150 random MILPs. The suite's, outside
      `test-binary-check.R`, is 3.0e-11 (the expert's count).
    - Wrong results: 6.4e-8 and 3.4e-7. So the threshold sits
      between 2.2e-9 and 6.4e-8, near the gap's 1.4e-9 to 4.4e-8.
    - Measured 2026-12-28, before and after: the sweep's successes
      fall from 268 to 266, its wrong successes from 3 to 1 (cases 68
      and 194 become `optimal_inexact` without success), and no right
      result loses its success. The Klee–Minty grid is unchanged (85
      successes, 1 wrong), the MILPs stay right, and the suite passes
      unchanged. With the tolerance (2026-12-28, zuqp#42) the grid has
      103 successes, 1 wrong, and the sweep is unchanged; the one-flip
      check below makes both wrong successes right or flagged.
    - The sweep's oracle is enumeration with HiGHS leaves. HiGHS's
      default `qp_regularization_value`, 1e-7, biases a leaf at costs
      1e-6: case 68's optimum moved by 9%. With 1e-12, the oracle of
      `test-binary-check.R`'s two cases, an enumeration of each leaf's
      active sets that uses no solver agrees to 3e-10. At 1e-12 three
      more successes at costs times 1e-3 read as wrong, with zuqp's
      value below HiGHS's by up to 7.4e-9 of it: HiGHS's error, not
      zuqp's.
    - Re-solving each leaf one binary away from the incumbent's, every
      time, was rejected then: on top of this check it caught case 238
      and the Klee–Minty case below, but in fresh workspaces it added
      141% to 239% to a branch and bound's time (the expert's timing,
      n = 20 to 100). The one-flip check below solves only the leaves
      the multipliers leave open, in one warm workspace.
  - **The one-flip check,** decided 2026-12-28 by the maintainer, from
    the expert recommendation on zuqp#40 (D18 amended a third time).
    The re-solve certifies the incumbent's leaf; this checks the choice
    of leaf. When the re-solve passes, its multipliers bound every other
    leaf. The optimal value `V(b)` of the leaf whose binaries are fixed
    at the sides `b` is convex in `b`, and the leaf's multipliers are a
    subgradient: with zuqp's sign (`H x + f + lam = 0`),
    `V(b) >= V(b*) - lam'(b - b*)`. So the leaf with binary `i` moved by
    `step_i` to its other side is at least `V(b*) - dec_i`, with
    `dec_i = lam_i step_i`, and every leaf is at least `V(b*)` less the
    sum of the positive `dec_i` (`zqp_leaf_bound()`, in the caller's
    units, past `f_exp`).
    - When that sum is within the tolerance, no leaf is better and
      nothing more is solved. The tolerance is `ZQP_BNB_TOL` of the
      objective's terms at the leaf, plus the caller's `abs_subopt` and
      `rel_subopt` times `|J|`, the suboptimality a branch and bound may
      already accept (`zqp_leaf_tol()`).
    - Otherwise each leaf one binary away whose own `dec_i` is above the
      tolerance is solved (`zqp_run_leaves()`). It is snapped, polished
      when asked and checked at `ZQP_BNB_TOL`, as the incumbent's leaf
      is, and each has its own `eta_prox` and `eps_prox`
      (`zqp_flip_leaf()`).
    - A QP's leaves share one DAQP workspace. It is set up warm from the
      working set of the incumbent's leaf, and each later leaf updates the
      sides and solves warm from the last. `H` is factored again when a
      leaf's `eps_prox` differs (D23's Proximal). An LP's leaves are
      solved one-shot each, which measured faster than one shared
      workspace.
    - A leaf that beats the incumbent's by more than `ZQP_BNB_TOL` of the
      larger terms plus that suboptimality (`zqp_leaf_beats()`) means the
      tree chose the wrong binaries. The best such leaf is the point
      reported, and `value` is at it; `code`, `nodes` and the tree stay
      DAQP's.
    - With one binary the two leaves are every leaf, and the result is a
      success. With more, it is a success only when the better leaf's own
      multipliers certify every leaf; otherwise it is `optimal_inexact`
      with `success = FALSE`, at the better point.
    - A leaf the check solves must be known to be no better (amended
      2026-12-29, zuqp#57). One DAQP calls infeasible is. One that passes
      the leaf's check and does not beat the incumbent is. One that
      passes D23's own check, `rho` at most `ZQP_KKT_TOL`, though not the
      leaf's `ZQP_BNB_TOL`, is when it is worse than the incumbent by
      more than `ZQP_KKT_TOL` of its own terms plus the caller's
      suboptimality (`zqp_leaf_worse()`): that close to stationary, its
      value is that close to its optimum. Any other leaf, one DAQP did
      not solve (an iteration limit, `unbounded`) or one that fails
      otherwise, is unknown, and when no leaf beats the incumbent the
      result is `optimal_inexact` without success. Before, such a leaf
      was skipped and the incumbent certified.
      - The `zqp_leaf_worse()` rule keeps the corpus's S1 case 57 a
        success: its leaf one flip away has `rho` above `1e-8` and is far
        worse. Without it, that case lost its success.
    - Nothing allocates while DAQP owns memory (§12). The outcomes are
      R's, allocated before the leaves' setup, and the snap, polish and
      checks run after `zqp_run_leaves()` has freed DAQP's workspace. A
      setup whose workspace is incomplete (zuqp#38) frees it, and the
      solve raises `zuqp_alloc_error`.
    - `solve_raw()`'s attribute `"daqp"` has `resolve_bound`, the sum over
      the tolerance (1 or less certifies every leaf), `resolve_flips`, the
      leaves solved, and `resolve_better`. Each is `NA` when the check did
      not run: no re-solve, or a re-solve that failed.
    - Measured 2026-12-28 on macOS arm64, before and after, with the
      enumerations of the leaf's check above. The sweep's 300 MIQPs go from 270 successes, 1
      of them wrong, to 269, all right: case 238 becomes
      `optimal_inexact` without success, at the optimum. The 180-case
      Klee–Minty grid keeps its 103 successes, and its wrong one becomes
      right, at `(0, 0, 1e7)`. The 150 MILPs stay right. No right result
      loses its success, and every result but those two keeps its status,
      success and value, to 1e-12 relative.
    - The bound certifies 62 of the sweep's 270 successes, 102 of the
      grid's 103 and 90 of the 150 MILPs, with no leaf solved. Over the
      rest, 318 leaves were solved in the sweep, 1 in the grid and 65
      for the MILPs, against 551, 103 and 289 for every leaf one flip
      away.
    - Cost, measured 2026-12-28 on 10 random MIQPs (`random_miqp()`,
      `rank = n / 2`) and their MILPs (`H = NULL`) per row, at costs
      times 1 and 1e-3: `qp_solve()`'s median time, before and after.
      None of the 120 found a better leaf; none is certified by its
      bound, so this is the check's whole cost.

      | `n` | binaries | `H` | costs | before (ms) | after (ms) | ratio, median (max) | leaves solved, median (max) |
      | --- | --- | --- | --- | --- | --- | --- | --- |
      | 20 | 4 | rank 10 | 1 | 0.124 | 0.154 | 1.26 (1.46) | 2 (4) |
      | 20 | 4 | rank 10 | 1e-3 | 0.128 | 0.169 | 1.34 (1.44) | 3 (3) |
      | 20 | 4 | LP | 1 | 0.107 | 0.125 | 1.16 (1.40) | 1.5 (3) |
      | 20 | 4 | LP | 1e-3 | 0.107 | 0.128 | 1.18 (1.42) | 1.5 (3) |
      | 50 | 6 | rank 25 | 1 | 0.720 | 1.145 | 1.61 (1.82) | 4.5 (6) |
      | 50 | 6 | rank 25 | 1e-3 | 0.966 | 1.455 | 1.52 (1.89) | 4 (6) |
      | 50 | 6 | LP | 1 | 0.332 | 0.471 | 1.39 (1.83) | 1 (3) |
      | 50 | 6 | LP | 1e-3 | 0.379 | 0.505 | 1.36 (1.83) | 1 (3) |
      | 100 | 10 | rank 50 | 1 | 5.780 | 9.016 | 1.49 (1.68) | 6 (8) |
      | 100 | 10 | rank 50 | 1e-3 | 6.920 | 11.248 | 1.67 (1.97) | 7 (8) |
      | 100 | 10 | LP | 1 | 2.392 | 3.646 | 1.60 (1.93) | 2 (4) |
      | 100 | 10 | LP | 1e-3 | 2.629 | 4.041 | 1.66 (1.96) | 2 (4) |

      So a branch and bound on the proximal path takes 1.16 to 1.67 times
      as long in the median, more at larger `n`, as the expert measured
      (1.15 to 1.65). A positive definite `H` and a problem without
      binaries never reach the check.
  - **What it misses: a better leaf two flips away.** The check corrects
    the choice of leaf only when a leaf one binary away is better. When
    the bound leaves leaves open but none of those one flip away beats
    the incumbent's, the result is a success, though a leaf two or more
    flips away might be better; and when one does, the better leaf is
    reported, not searched from.
    - None is known. Before the check, the sweep's case 238 (costs times
      1e-3, 0.86% of the value and 1.6e-6 of the terms off, its leaf
      right at gap 2.2e-12 and `rho` 1.4e-11) and the grid's Klee–Minty
      case (`H = diag(0, 1, 0)`, `b3 = 1e7`, costs times 0.01, the box)
      were the wrong successes left; both had a better leaf one flip
      away. In the Klee–Minty case DAQP's incumbent is infeasible, `x3`
      15.8 above `b3`, and below its leaf by 2.4e-6 of the terms, so the
      one-sided check passed the leaf of the wrong binary, 4e-7 off.
    - Case 238 shows the other limit: its better leaf is the optimum, but
      its own multipliers do not certify the leaves past it, so the
      result is `optimal_inexact` without success.
    - Before the remedies the grid had 88 wrong successes. 84 became
      right, 95 had no success (40 whose re-solve fails D23's check, 54
      flagged, 1 cycling), and 19 that were right lost their success, at
      cost scales of 1e-6 and below with the box. With the tolerance
      (zuqp#42) the leaf of each re-solve is solved relative to its own
      costs: 18 of those without success, whose leaves stopped at `rho`
      0.125 to 0.5, are right successes (their leaves' `rho` at most
      6e-10), so the grid has 103 successes and 76 `optimal_inexact`,
      and with the one-flip check all 103 are right.
- Tolerances are DAQP's defaults, exposed in `qp_settings()` with
  DAQP's names (§5).

## 9. The vendored library, as zuqp uses it

- The pin is the release v0.12.1 (`08b456a`), under `src/vendor/daqp/`
  as the shared native-code rule asks (D19, superseding D13's commit
  pin). Only v0.12.1 redoes a failed `daqp_update_ldp()` before the next
  solve, and it reports inconsistent duplicate equalities as infeasible
  instead of −6.
- `src/vendor/daqp/`: 11 `src/*.c` files (`presolve.c` is new since
  `361ce54`) and 13 `include/*.h`, with upstream's `LICENSE`, carried
  into `inst/COPYRIGHTS`. `multistage.{c,h}` is left out (it needs
  BLASFEO), and neither directory's `CMakeLists.txt` is copied.
- `src/vendor/PROVENANCE` records the tag, the commit, the archive, the
  SHA-256 per file and the patches.
- Built with `DAQP_SINGLE_PRECISION` undefined (double) and
  `-DPROFILING` defined (D10); `DAQP_SOFT_WEIGHTS` is left at DAQP's
  default (it only adds workspace fields that are allocated on demand).
  The `codegen/` and `interfaces/` directories are not vendored.
- `tools/vendor-daqp` fetches the release, copies the files, and writes
  `src/vendor/PROVENANCE`.
- Patches: none. The only stdio is an unused `<stdio.h>` include, and
  the sources are clean under clang 21 and gcc 16 with `-std=c99 -Wall
  -Wextra -pedantic` (§4). Measured in Stage 1 (2026-12-26, #6):
  - Warnings: none. `ctest/` builds every DAQP file with `-std=c99 -Wall
    -Wextra -pedantic -Wstrict-prototypes -Wmissing-prototypes -Wshadow`
    and fails on any compiler message: clean under gcc 15.2 and clang
    21.1 (Ubuntu), Apple clang 21, and Rtools' gcc 14.3 (Windows). Also
    clean locally under clang 21 and gcc 16 with CRAN's `-std=gnu23
    -O2`/`-O3 -Wall -pedantic` (and `-Wextra`, `-Wconversion
    -Wno-sign-conversion`), and gcc 16's `-flto -Wlto-type-mismatch
    -Wodr`. `R CMD check` reports nothing from DAQP's files on any leg,
    and its compiled-code check is clean.
  - Symbols: `nm -u` of the 11 objects lists `calloc`, `malloc`, `free`,
    `memcpy`, `memmove`, `memset`, `sqrt` and `clock_gettime` (and
    `bzero` on macOS). `tools/verify-vendor` and `test-symbols.R` fail on
    anything R's compiled-code check refuses, and `test-symbols.R` reads
    the linked shared object too, since an object built for link-time
    optimisation (the gcc-asan container's `-flto`) is IR whose listing
    leaves out what the link resolves.
  - Windows: Rtools' gcc builds `utils.h` with `<windows.h>` under
    `PROFILING` without a message, and the timer
    (`QueryPerformanceCounter`) stops a solve at a `1e-9` s
    `time_limit` with `TIMELIMIT`. The DLL's exports come from
    `src/zuqp-win.def` (`R_init_zuqp` only): without it R's Windows link
    exports every global symbol, DAQP's included, which the Stage 0
    symbol test caught.
  - glibc: under a strict `-std=c99` (no GNU or POSIX feature macro)
    `utils.c` does not compile: `<time.h>` then hides `struct
    timespec`, `clock_gettime()` and `CLOCK_MONOTONIC`. R compiles C in
    a GNU mode (`-std=gnu99` and later), which shows them, so the
    package needs nothing; `ctest/`'s strict build on Linux defines
    `_POSIX_C_SOURCE=199309L`, the narrow exception §13 allows.
    `clock_gettime` needs no `-lrt` on any leg (glibc 2.17 and later
    have it in libc).
- Re-vendor at release boundaries, or out of cycle for a DAQP fix that
  changes a result.
- All DAQP calls go through `src/zqp_daqp.h`, which includes `api.h`
  and `utils.h` (for `daqp_update_ldp()`), so a re-vendor that renames a
  function touches one file. Decided 2026-12-26 (Stage 1): `utils.h`
  only where `ZQP_DAQP_UTILS` is defined before the include, because
  under `PROFILING` on Windows it includes `<windows.h>`, whose macros
  R's headers do not expect; a file that includes R's headers never
  defines it (an `#error` holds that when they come first). C that needs
  `daqp_update_ldp()` and R's API wraps the call in a file without R's
  headers.

## 10. Errors

Every error inherits `zuqp_error`: `zuqp_invalid_argument` (shapes,
non-finite data, `NA` or `NaN` anywhere, logical matrices, data frames
and a plain vector for `A`, asymmetric `H`, `bl > bu`, a finite bound
beyond `1e30`, `length(binary) + length(binary_rows) > n`, an infinite
side on a binary bound or row, `H = NULL` without `f`, an equality row
whose status an update would change, `qp_update(H =)` on an LP model),
`zuqp_invalid_model` (a `zuqp_invalid_argument`: a model whose external
pointer is null, as after `readRDS()`, checked in C before any
dereference; D22), `zuqp_infeasible` (only from `qp_solve_quadprog()`,
to match `quadprog`), `zuqp_setup_error` (DAQP's setup or update
returned a negative flag other than −1: `OVERDETERMINED_INITIAL` from
`setup_daqp_bnb()` or `daqp_update_ldp()`, `NONCONVEX` from the
factorisation with `eps_prox = 0`; the message carries the status
name), and `zuqp_internal_error`. At v0.12.1 setup and update return −1
for `0·x = 1` and inconsistent equalities; that is the `infeasible`
status, not a `zuqp_setup_error` (D19). Solve outcomes are statuses,
not conditions (§5). Decided 2026-12-27 (Stage 3):
`qp_solve_quadprog()` raises a plain `zuqp_error`, naming the status,
for an outcome that is neither a solution nor `infeasible` (§5).
Decided 2026-12-27 (after Stage 3): a `factorized` that is not `TRUE`
or `FALSE`, and with `TRUE` a zero or non-finite diagonal entry of
`Dmat`, are `zuqp_invalid_argument` (§5).
Decided 2026-12-27 (Stage 4): `zuqp_invalid_model` also covers a list of
class `zuqp_model` that does not hold a model's pointer, checked in C by
the pointer's tag; anything not of that class is a plain
`zuqp_invalid_argument`. An update DAQP refuses with a flag other than −1
is a `zuqp_setup_error` too, raised after the model has taken it (§7).

Decided 2026-12-28 by the maintainer, from the expert recommendation on
zuqp#38: memory that DAQP's setup or a model could not allocate is a
`zuqp_alloc_error`. zuqp checks DAQP's workspace after every setup that
returns (§11, §12): one-shot, a branch and bound's re-solve, and a
model's, at `qp_model()` or when an update or solve sets it up again.
A model's own arrays (§11) have the class too, with their message.

Warnings inherit `zuqp_warning`, as zuprima's do, so `zuqp_error` is the
root of errors only (D22); `zuqp_large_problem` (§11) is one.

## 11. Limits

- Dimensions: DAQP uses `int`; `n` and `m` above `2^31 − 1` are refused.
  In practice the solver is meant for `n` in the tens to low thousands;
  `qp_solve()` warns (`zuqp_large_problem`) above `n = 5000`, pointing to
  `osqp`.
  Decided 2026-12-27 (Stage 2): the limits are `n <= 46339`,
  `n * nrow(A) <= 2^31 − 1` and `n + nrow(A) <= 2^31 − 1`, each a
  `zuqp_invalid_argument` checked on the dimensions before any matrix is
  made dense, and again in C. DAQP forms its factor's size
  `(n + 1)(n + 2) / 2` and `A`'s `n * nrow(A)` as `int` products, which
  overflow first (zuqp#26).
- Iterations: `iter_limit` defaults to DAQP's 10,000. In a branch and
  bound it bounds each relaxation, not the tree (D19).
  Measured 2026-12-27 (Stage 2): DAQP's loop runs while the count is below
  `iter_limit`, so a solve that reports `k` iterations needs
  `iter_limit = k + 1`; `iter_limit` is at least 1.
- Time: `time_limit` passes through and depends on `PROFILING` (§4);
  the CI matrix tests that it terminates a solve on every platform.
  Measured 2026-12-27 (Stage 2): DAQP reads its timer every 32
  iterations, so a solve shorter than that never stops on time.
  Interrupts are checked between solves in batch code, never inside
  DAQP, which has no interrupt hook; a long branch and bound is stopped
  with `time_limit`, not `Ctrl-C`.
- Branch and bound: only `time_limit` and the pruning tolerances stop
  it, since `iter_limit` applies per relaxation and DAQP has no node
  limit (D19). `rel_subopt` and `abs_subopt` prune the tree and are
  the documented way to trade optimality for time (`fval_bound` did
  too until 2026-12-29; it is now checked after the tree, zuqp#59); a limit
  reached with an incumbent returns `feasible`, not an error.
  Measured 2026-12-27 (Stage 5): bnb.c reads its timer every 32 nodes,
  the first time at node 32, so a branch and bound shorter than that
  never stops on time; a knapsack stopped there with an incumbent
  (`feasible`) and an infeasible parity problem without one
  (`time_limit`, no point). With `iter_limit = 3` a tree of 9 nodes and
  11 iterations finished as without a limit, and with 2 its root
  stopped. A solution within `abs_subopt` or `rel_subopt` of the optimum
  is reported `optimal`, in fewer nodes (the knapsack: 309 in 43 nodes,
  277 in 9 with `abs_subopt = 50`); `fval_bound` below the optimum
  makes the result `infeasible`. On an LP's
  proximal path `iter_limit` counts the inner iterations of every
  proximal step, so the smallest limit that solves is not monotone (the
  knapsack's root solved at 11 and 13 but not at 12 or 14).
- A QP that DAQP would take as diagonal (D23 amended, zuqp#47, §8):
  its off-diagonal entries all at most `zero_tol`, and its entries of
  `H` and `f` all below 1. `test-diagonal-h.R` straddles `zero_tol`
  (at it, either sign, and a part in 2^52 above), `zero_tol` set to
  1e-12, `max|H_ij|` at `1 - 2^-53` and 1, `max|f|` below 1 and at 1,
  an exactly diagonal `H`, and the cap at 1023.
- A boxed QP whose costs dwarf `H` (D23 amended, zuqp#50, zuqp#52,
  §8): `kappa = max|f_j| / (max|H_jj| max(1, b))` above 1e7, every
  variable with two finite bounds and `eps_prox` automatic.
  `test-tiny-h.R` straddles `kappa` at 1e7 by one bit either way, with
  bounds of 10 and of 0.5, a negative cost, a variable with one
  infinite bound, a binary, and an `eps_prox` the caller set (1e-5, 0,
  and an automatic -1e-4); `ctest/zqp-test.c` (`scale`) does the same
  in C, with an LP and an `H` of zeros, and the leaf's own `eps_prox`
  (`binary`).
- Small costs (D23, §8): an LP's costs are scaled when `max|f|` is
  below 1, by `2^k` with `k` at most 1023; the KKT check flags `rho`
  above `1e-4`. `test-small-costs.R` straddles both: `max|f|` at
  `1 - 2^-53`, 1 and `1 + 2^-52`, at `2^-1022`, `2^-1023` and `2^-1024`,
  and `rho` at `1e-4` and a part in a million either side. A QP's
  automatic `eta_prox` is relative to its costs when `max|f|` is below
  1, with a floor of `1e-10 max|H_jj| max(1, b)`, and DAQP's own when
  that is 1 or more (zuqp#42): `test-small-costs.R` straddles `max|f|`
  at `1 - 2^-53`, 1 and `1 + 2^-52`, and the floor at costs of 1e-300;
  `ctest/zqp-test.c` checks the same by hand. A branch and
  bound's re-solved leaf is flagged above `1e-8` (D18 as amended, §8);
  `ctest/zqp-test.c` straddles both thresholds of `zqp_kkt_passes()` by
  a part in a million. A leaf one flip away beats the incumbent's past
  `ZQP_BNB_TOL` of the terms plus the caller's suboptimality, and the
  leaf's bound certifies every leaf within the same (zuqp#40):
  `ctest/zqp-test.c` straddles `zqp_leaf_beats()` by a part in a
  million and checks `zqp_leaf_tol()` by hand.
- The one-flip check's leaves and the re-solve's gap (zuqp#57, zuqp#69,
  §8): a leaf that passes only D23's own check is no better when it is
  worse by more than `ZQP_KKT_TOL` of its terms plus the caller's
  suboptimality; `ctest/zqp-test.c` (`flips`) straddles
  `zqp_leaf_worse()` by a part in a million, and checks NaN and the
  caller's suboptimality. The gap's floor is
  `sum |f_j| min(1, max(|l_j|, |u_j|))` over boxed variables;
  `ctest/zqp-test.c` (`binary`) checks it with a bound below 1 and with
  one variable unboxed.
- `unconstrained.solution` (zuqp#64, §5): `NA` when the smallest pivot
  of `chol(Dmat)`, squared, is at most `1e-12` of `max(diag(Dmat))`;
  `test-quadprog.R` straddles it by a part in a million either side.
- Binary constraints: `length(binary) + length(binary_rows)` at most
  `n` (D17). Decided 2026-12-27 (Stage 5): the count is of bounds and
  rows named, equal-sided ones included (§6), checked in R as a
  `zuqp_invalid_argument` and again in C.
- The review's limits (zuqp#59, zuqp#60, zuqp#63, zuqp#67, zuqp#68, §8):
  `fval_bound` at the value, an ulp above and an ulp below
  (`test-fval-bound.R`, one-shot, semidefinite, LP, binary and model);
  the primal check at `primal_tol` on the global scale
  (`test-tiny-h.R`); the PSD test at `1e-10` of `max|H_ij|`, a part in
  1e6 within and 1e-3 past (`test-semidefinite.R`); an LP's per-variable
  floor at `1e-11`, a part in 1e6 either side of `ZQP_KKT_TOL`
  (`ctest/zqp-test.c`, `stationarity`); polish's sign test at its limit
  at scales `1e-16` and `1e6` (`test-semidefinite.R`, `ctest`
  `polish`). Two limits are recorded, not fixed. In an LP, a variable
  whose terms are all below `1e-15` of the problem's largest is not
  certified by the check, which measures it against its floor. A model
  with exact regularisation is not capped (zuqp#68), so a binary whose cost is below about `2^-53`
  of `delta (l + u) / 2` loses it there; `qp_solve()` keeps it.
- Memory: DAQP allocates with `malloc` and does not check for failure.
  zuqp validates sizes before setup. Measured 2026-12-27 (Stage 7):
  swept with nothing exempt, most of DAQP's failed allocations crash,
  and one does worse. A null `work->v` makes DAQP ignore `f` and report
  the wrong point as optimal (zuqp#38).
  - Decided 2026-12-28 by the maintainer, from the expert recommendation
    on zuqp#38: after each setup that returns, zuqp checks every array
    it should have made (`zqp_daqp_allocated()` in `src/zqp_run.c`):
    the iterates; the LDP's `scaling`, `dupper`, `dlower` and `sense`;
    `M` and `Mu` with general rows; `Rinv` or `RinvD` with `H`; `v`,
    since zuqp always passes `f` (D22); and the branch and bound's
    arrays with binaries. On a null one it frees the workspace and
    raises `zuqp_alloc_error` (§10). DAQP stays unpatched (D19).
  - A crash inside setup, which writes through the null pointer before
    it returns, stays out of zuqp's reach and out of scope, as for
    every vendored C library in the family. `alloc-failure.yaml`
    therefore still exempts `zuqp.so`'s own allocations and sweeps R's.
  - Measured 2026-12-28, failing each of DAQP's allocations in turn
    over 8 problems, 210 positions through R: before, 167 crashed, 4
    were wrong successes (the null `v`) and 39 survived by chance;
    after, 77 crash, 130 are `zuqp_alloc_error`, 3 survive and none is
    wrong. Most of the 90 fewer crashes were in `daqp_solve()`, after
    setup. `ctest/alloc-test.c` sweeps 175 positions of 8 problems
    without R: 4 wrong before; 114 refused, 59 crashes in setup, 2
    right and none wrong after.
  - Upstream: darnstrom/daqp#317. At DAQP's master (`a6483bc`) the
    null `v`, and a null `Rinv`, are `DAQP_EXIT_UNSUPPORTED` from
    setup instead, through a check `update_ldp_qp()` gained after
    darnstrom/daqp#308. A re-vendor would make them a
    `zuqp_setup_error` (`unsupported`), no wrong answer but misnamed,
    until DAQP returns a flag for out of memory.
  - A model's own arrays are failed one at a time through a test hook,
    `zqp_model_fail_alloc()`: each failure is the `zuqp_alloc_error`
    "zuqp could not allocate memory for the model.", and the finalizer
    frees what was made. A second hook, `zqp_daqp_drop_v()`, frees
    `work->v` after the k-th setup, as a failed allocation leaves it,
    for `test-conditions.R`.

## 12. Memory model

One external pointer per model owns the workspace and every array DAQP
reads. The workspace is zeroed before setup, and the finaliser calls
`free_daqp_workspace()` and then `free_daqp_ldp()` (D19; this section
had them the other way round before). `free_daqp_workspace()`
itself frees the branch-and-bound tree (`free_daqp_bnb()`) and, when
`work->settings` is not `NULL`, the settings struct. zuqp owns its
settings struct, so it sets `work->settings = NULL` before that call,
exactly as `daqp_quadprog()` does; forgetting this is a double free.
One-shot `qp_solve()` builds
the same structure on the C stack and heap and frees it before
returning, with R allocation of the result done after DAQP returns, so
an R error cannot leave DAQP memory behind. A workspace that setup
returned with an array missing (zuqp#38, §11) is freed the same way,
with DAQP's own free functions and `work->settings = NULL`, before
`zuqp_alloc_error` is raised; a model's is then zeroed and the model
is not ready, so the next update or solve sets it up again. What DAQP's
free functions skip after an early failure (they stop at a null
`lam` or `sense`) may leak; that is the cost of not patching DAQP.

## 13. Build, portability and CRAN

- C99 under the family's lint flags; DAQP's sources compile under the
  same flags or get a recorded, narrow exception.
- `DESCRIPTION`: no `Imports`, no `LinkingTo`; `Suggests: quadprog,
  testthat, withr` (`quadprog` as the oracle), and `Matrix` from the
  one-shot stage, which tests `Matrix` input (D22).
- `src/Makevars`: `PKG_CFLAGS = $(C_VISIBILITY)`, `PKG_CPPFLAGS =
  -DPROFILING -I vendor/daqp/include`; `R_init_zuqp` the only export; no BLAS
  or LAPACK needed. On Windows `include/utils.h` pulls in `<windows.h>`
  for the timer; it builds under Rtools, and `clock_gettime` needs no
  extra library on the Linux and macOS legs (§9, measured 2026-12-26).
  `src/zuqp-win.def` makes `R_init_zuqp` the DLL's only export.
- Warnings under CRAN's gcc and clang flags and the compiled-code check:
  none (§9, measured 2026-12-26). The one exception to the lint flags is
  `ctest/`'s `-D_POSIX_C_SOURCE=199309L` on glibc under `-std=c99`.

## 14. Testing

- **The oracle is `quadprog`**: for every random strictly convex problem
  with a known feasible point, `qp_solve()` and `solve.QP()` agree on `x`
  and the objective to `1e-8` relative, and `qp_solve_quadprog()`
  returns the same list. quadprog's own equality multipliers can come
  out negative, so the oracle compares those up to sign (D16).
- **Known solutions**: a port of DAQP's MIT-licensed Julia test
  generator, which builds QPs with a known solution and a chosen
  condition number, is a better extra oracle than more of the
  Maros–Mészáros set (D21).
- **Maros–Mészáros** (D21), in two tiers and with no QPS reader, so zuqp
  parses no files and is not `untrusted-input`:
  - CRAN tier: a generated fixture of 26 small problems (about 36 KB),
    only those of CUTE origin, whose SIF versions are BSD-3-Clause
    (`ralna/SIF`, the notice in `inst/COPYRIGHTS`), plus the paper's
    QPTEST.
  - CI tier: the 72 dense problems (`n ≤ 1000`) of
    `qpsolvers/maros_meszaros_qpbenchmark` at a pinned commit, converted
    inside the job, never redistributed. It starts with an
    expected-failure list: DAQP at `361ce54` called QCAPRI and QFORPLAN
    infeasible, wrongly (Clarabel solves both).
  - Reference objectives come from the OPT column of Maros's
    `00README.QP` (8 digits; HS268 and S268 are listed at 5.7e-7 where
    the optimum is 0), with scaled KKT residuals beside them. The set as
    a whole has no licence, so nothing else is redistributed.
  - Decided 2026-12-27 (Stage 6), where the lines above were silent:
    - The 26 are the smallest CUTE-origin problems: CVXQP1_S to
      CVXQP3_S, DUAL1 to DUAL4, DUALC1, DUALC2, DUALC5, DUALC8, GENHS28,
      HS118, HS21, HS268, HS35, HS35MOD, HS51 to HS53, HS76, LOTSCHD,
      QPCBLEND, S268, TAME and ZECEVIC2.
    - `tools/maros-meszaros/make-fixture` decodes them from `ralna/SIF`
      at `5458867` with SIFDecode v3.1.2 and evaluates them with CUTEst
      v2.7.3 at 0 and at a second point. A SIF file is a program, not a
      table, so only CUTEst can read it. The script checks that CUTEst's
      values at the second point equal the quadratic model built at 0,
      and that each problem has the README's `N` and `M`. clarabel must
      reach the OPT to 1e-6 before anything is written.
    - QPTEST is transcribed from the set's QPTEST file. It has no
      constant: its OPT, 4.371875, is `solve.QP()`'s value.
    - The fixture is 52 KB, not 36 KB, because it stores `H` and `A`
      dense.
    - At the defaults, all 27 meet the OPT to 1e-6 relative and have
      KKT residuals of at most 2.1e-10. The largest misses are DUALC5's
      5.6e-7 and DUALC2's 3.7e-7. clarabel misses by the same amounts,
      so the gap is in the README's OPT, not in either solver.
    - Under gctorture, the test solves a floor of seven of the problems.
  - Decided 2026-12-27 (Stage 6) for the CI tier: "dense" means at most
    1000 variables and at most 1000 rows besides the bounds, which gives
    the 72.
    - qpbenchmark's own `maros_meszaros_dense.py` counts every finite
      side and every bound as a constraint, so it keeps only 62 of them.
    - The pin is `afa738d`. Its `data/` is byte for byte the data at
      `0cae37f`, where #18 was measured.
    - The job reads the `.mat` files with R.matlab and SparseM, which
      are installed only there. R.matlab's `Matrix` class refuses files
      whose row indices are unsorted.
    - At v0.12.1, QFORPLAN fails everywhere (#18). QCAPRI's outcome
      depends on the platform.
      - On macOS arm64, Apple clang's default FMA contraction makes DAQP
        call it infeasible.
      - Built with `-ffp-contract=off`, the same Mac solves it, and so
        does CI's x86_64 Linux. Both reach OPT to 4e-9.
      - So `expected-failures.csv` gives each entry a `fails_on` pattern
        on `R.version$platform`: a problem must fail where its pattern
        matches and pass elsewhere. An expected failure that passes
        fails the job, so the list cannot go stale.
    - On CI's Linux 71 of the 72 pass; on macOS arm64, 70.
- **Warm starts**: a model updated `k` times gives the same `x` as `k`
  cold solves, with fewer iterations (recorded, not asserted); an
  update of `H` keeps the active set (the sense-aliasing contract of
  §7) and an update that changes a row's equality status is refused.
  Warm solves after `infeasible`, after an iteration limit and after an
  update DAQP refused match cold solves (D19, D22).
- **Edge cases**, each a permanent regression: infeasible bounds,
  unbounded LP, `H = NULL` with bounds, singular `H` (`regularised`
  reads `TRUE`), duplicate constraint rows, inconsistent duplicate
  equalities (`infeasible`, D19), all-equality problems, `n = 1`,
  `±Inf` bounds, a bound on one side only, binary constraints on a
  knapsack instance with a known optimum, binary constraints with a
  singular `H` and with `H = NULL`, against brute-force enumeration
  (D19).
- **Limits**: `time_limit` stops a branch and bound and returns
  `feasible` with an incumbent or `time_limit` without; `iter_limit`
  returns `iteration_limit` on a problem without binaries.
- **Semidefinite accuracy** (Stage 5): zuactglm's inner-problem cases in
  the split form, against a port of its brute-force oracle (MIT, the
  same author), with LPs of published optimum and QPs built from their
  KKT conditions.
- **Small costs** (D23, `test-small-costs.R`): Klee and Minty's cubes
  and Chvátal's example at scales from 1 to 1e-300, against their
  optima, duals and values worked out by hand. The suite's LPs at
  `2^-k` times unit costs, the same bits as at unit costs. A cut of the
  planted-optimum sweep. A model updated to small costs with another
  optimum. The knapsack against enumeration, with its pruning settings.
  Polish at small scale. The check, on a semidefinite QP and on made-up
  outcomes. `f = 0` and subnormal costs. The tolerance (zuqp#42): three
  QPs of the expert's sweep against optima certified by their active
  sets' KKT systems, the `eta` DAQP is given either side of
  `max|f| = 1`, under a set `eta_prox` and `dual_tol` and at its floor,
  a positive definite QP solved to the bit whatever `eta` is, a model's
  `eta` after updates of `f`, `H` and the bounds against a cold one,
  and a branch and bound's re-solved leaf against its optimum by hand.
  Diagonal (zuqp#47, `test-diagonal-h.R`): the 2x2 repro against its
  closed form, its duals at a bound against stationarity, and the `H`
  and `f` DAQP is given to the bit; the straddles above; hscale.R's
  families, cut to 8 positive definite and 8 semidefinite problems at
  `s` of 1e-12, 1e-15 and 1e-100, against the KKT conditions of the
  problem at scale 1; a model updated in and out of the scaling, warm
  as cold; and two branch and bounds against enumeration by hand, one
  through exact regularisation and the re-solved leaf. Proximal
  (zuqp#50, zuqp#52, `test-tiny-h.R`): hscale.R's `pd_H` family, 40
  problems at `s` of 1e-10, 1e-12 and 1e-15, against optima certified
  by the KKT system of their active sets (`kkt_certified()`, the guess
  from any solve, never trusted); 30 boxed MIQPs at 1e-9, 1e-10 and
  1e-12 against enumeration over such leaves (`certified_leaf()`); the
  straddles above; a model walked into and out of the rule by `f`, `H`
  and the bounds, warm as cold on the same path; and a sample of the
  suite's families below the rule given the caller's `eps_prox`.
- **Branch and bound on the proximal path** (D18 as amended,
  `test-binary-check.R`): Klee–Minty with `x1` binary, three `H`, costs
  from 1 to 1e-7 and `b3` up to 1e7, boxed or not, never a wrong
  success, against its leaves worked out by hand; indicators with no
  curvature at four scales against enumeration with `solve.QP()`
  leaves; the re-solve on made-up outcomes either side of 1e-8, its
  failure, and a binary row; two MIQPs of the expert's sweep whose leaf
  the re-solve got wrong at `rho` 6.4e-8 and 3.4e-7 (zuqp#40), against
  their enumerated optima; a model updated to a case the re-solve
  flags and back, warm as cold; exact regularisation as DAQP receives
  it, and through `fval_bound` and model updates of `f`, the sides and
  `H`. `ctest/zqp-test.c`'s `binary` group checks the plain C by hand,
  and a model the re-solve ran on bit for bit as its twin.
- **The one-flip check** (D18 amended a third time, zuqp#40,
  `test-binary-flips.R`): the Klee–Minty case that was a wrong success
  at its optimum `(0, 0, 1e7)`; the sweep's case 238, hard-coded,
  `optimal_inexact` at its optimum enumerated over leaves certified in
  base R; made-up incumbents on leaves whose values are known (QP and
  LP): certified with nothing solved, a flip solved and not better, a
  better leaf that certifies itself, one that does not, and one binary;
  the bound in the caller's units at costs times 1e-6; the raw fields
  `NA` where the check does not run; a model across it, warm as cold.
  The Klee–Minty and case 238 tests read DAQP's own incumbent, which
  differs by platform: the macOS arm64 tree picks the wrong leaf, Linux
  gcc at `-O0` the right one, and either way the result must be the
  optimum. `test-conditions.R` loses `v` in a made-up incumbent's
  neighbours' setup, a QP's and an LP's, for `zuqp_alloc_error`. `ctest/zqp-test.c`'s `flips` group checks the bound, the
  tolerance, the comparison and the flipped leaf's `eta_prox` and
  `eps_prox` by hand, and `zqp_run_leaves()` against `zqp_run_once()`
  of each leaf, with `eps_prox` changing between a QP's leaves; and
  `ctest/alloc-test.c` fails each of DAQP's allocations in turn in the
  leaves' shared workspace.
- **zuqp's plain C without R** (Stage 7): `ctest/zqp-test.c` checks the
  four files that include no R header against generated problems,
  `daqp_quadprog()` and answers worked out by hand. It is the suite of
  the weekly mutation run (Mull, under AddressSanitizer), whose
  survivors are read and are not gated. On 2026-12-27, 46 of the 341
  mutants survived (86%). Each was read: equivalent (`>` for `>=` in a
  running maximum, a flag DAQP never returns, a loop bound that reads
  one element into the same work buffer), or a term made redundant by
  stationarity. The first run had 76 survivors (77%). Tests were added
  for each real gap it showed: polish's residual, rank tolerance,
  pivoting, limits and lower bounds; a second row; the warm start after
  an `H` update; and `n_prox` of an eliminated LP.
- **Allocation failure** (Stage 7): `tools/alloc-exercise.R` takes every
  `.Call` path once, with each answer worked out by hand. `alloc-failure`
  fails each of R's allocations in it in turn, and each must end in R's
  error. DAQP's own allocations are exempt (§11, zuqp#38). They are
  failed one at a time without R instead: `ctest/alloc-test.c` builds
  DAQP with `-include ctest/hook.h`, a counter on `malloc()` and
  `calloc()`, and fails each allocation of eight problems worked out by
  hand in a forked child; none may be a wrong success.
  `ctest/zqp-test.c`'s `alloc` group sets each array that
  `zqp_daqp_allocated()` checks to NULL in turn, and `test-conditions.R`
  raises `zuqp_alloc_error` on every path through the test hook
  `zqp_daqp_drop_v()`.
- **Mapping tests**: duals' signs and order against the stationarity
  identity of §5, `active` as the final working set, `NA` duals and
  `active` when `success` is `FALSE` and after branch and bound (D16),
  `success` for every status (D18), `x` exactly on every active bound
  (D20), statuses for every DAQP exit flag DAQP can return on purpose,
  and the `unknown` fallback.
- Tests self-sufficient, under `shuffle = TRUE`, CRAN suite under 15 s.

## 15. Performance targets

Measured by `tools/run-benchmarks` against `quadprog`, `osqp` and
`ROI.plugin.qpoases`, with DAQP compiled exactly as the package compiles
it (not with CMake's `-O3`), recorded in the design:

- Single solves, `n = 20…500` dense, strictly convex: faster than
  `quadprog::solve.QP()` at every size. The ratio at `n = 10` is
  recorded, not targeted: `solve.QP()` checks little more than its
  arguments' dimensions, and at that size zuqp's checks of §6 cost as
  much as `solve.QP()`'s whole solve.
- A rolling sequence of 1,000 problems differing only in `f`: at least
  5× faster through `qp_model()` than 1,000 calls of `solve.QP()`.
- zuqp's overhead, R and C together, below 20 µs per solve for
  `n = 10`: `qp_solve()`'s median time less the median of the setup and
  solve times DAQP itself reports.

Amended 2026-12-28 (#33). The targets were "`n = 10…500`" and "overhead
of the R wrapper"; the overhead was always measured as above, and the
change to `n = 20` follows from what `solve.QP()` checks.

Two things keep a small solve cheap (#33). `qp_settings()` with no
argument returns its defaults checked once, when zuqp is built, and
`qp_solve()` takes a list `identical()` to them without checking it
again. And `zqp_prepare()`, without binaries, first tries a fast path:
double matrices and vectors with no class, of the right shapes, whose
values the full checks would accept and leave as they are. Their values
are checked in one pass in C (`zqp_fast_values` in `zqp_pack.c`): `H`,
`f` and `A` finite, `H` symmetric to the bit, and the sides within
`1e30` and ordered. The fast path returns the list the full checks
would, or `NULL`, and never signals a condition, so the full checks stay
the only source of errors, warnings and conversions. `test-prepare.R`
compares the two paths on every kind of input. An input the fast path
declines, an integer `H` or a near-symmetric one, pays the fast path's
checks on top of the full ones, a few microseconds.

`presolve` reruns on every update of a binary model (D19), so a warm
sequence of binary models pays for it on each update; the targets above
are for continuous problems, and a binary model's warm sequence is
recorded, not targeted.

Measured 2026-12-28 by `tools/run-benchmarks`, after #33, with R 4.6.2
on an Apple M1 (macOS), zuqp built by `R CMD INSTALL` with DAQP v0.12.1,
quadprog 1.5.8, osqp 1.0.0 (`eps_abs = eps_rel = 1e-8`, polishing) and
ROI.plugin.qpoases 1.0.3. The problems are random, dense and strictly
convex, with `n / 2` two-sided rows and a box. Each figure is a median.
Every solver's objective is within 1e-14 of `solve.QP()`'s. Stage 6's
`qp_solve()` column, measured the same way on 2026-12-27, is beside it.

| n | `qp_solve()` | Stage 6 | `solve.QP()` | Ratio | osqp | qpOASES (ROI) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 19.1 µs | 113 µs | 15.1 µs | 0.8× | 121 µs | 2.46 ms |
| 20 | 27.5 µs | 124 µs | 41.8 µs | 1.5× | 171 µs | 2.93 ms |
| 50 | 104 µs | 216 µs | 345 µs | 3.3× | 949 µs | 7.10 ms |
| 100 | 654 µs | 821 µs | 3.25 ms | 5.0× | 5.22 ms | 45.0 ms |
| 200 | 4.66 ms | 5.00 ms | 28.2 ms | 6.0× | 14.2 ms | 359 ms |
| 500 | 87.9 ms | 84.6 ms | 581 ms | 6.6× | 168 ms | 7.31 s |

- **Single solves: met.** From `n = 20` up, `qp_solve()` is faster than
  `solve.QP()`. At `n = 10`, recorded only, the ratio is 0.8×: 19.1 µs
  against `solve.QP()`'s 15.1 µs. The ratio is `solve.QP()`'s time over
  zuqp's.
- **The rolling sequence: met.** 1,000 problems that differ only in `f`
  (`n = 50`, 25 rows) took 15 ms through one `qp_model()`, which is 25.0×
  faster than 375 ms of `solve.QP()` calls. That works out at 2.1
  iterations per problem. Cold `qp_solve()` calls took 110 ms and 41.2
  iterations per problem.
- **zuqp's overhead: met.** At `n = 10`, `qp_solve()` takes 18.2 µs, of
  which DAQP's own setup and solve report 2.0 µs, so the overhead is
  16.2 µs. Stage 6 measured 108.6 µs, and the cached settings alone
  brought it to 47.7 µs.
- **A binary model's warm sequence (recorded only).** With `n = 12`, 4
  binaries and 200 updates of `f`, a model took 10 µs per problem and a
  cold `qp_solve()` 60 µs. A problem with binaries takes the full
  checks.

## 16. Decisions

| # | Question | Decision |
| --- | --- | --- |
| D1 | Solver | DAQP, vendored |
| D2 | Precision | double only |
| D3 | Matrix layout | transpose `A` to row-major in C, once per setup |
| D4 | Statuses | result fields; errors only for invalid input and refused setup |
| D5 | quadprog compatibility | a separate function with quadprog's shape |
| D6 | PSD `H` | DAQP's automatic regularisation, reported in `regularised` |
| D7 | Warm starts | through `qp_model()` only |
| D8 | Result shape | shared with `zuprima` (`x`, `value`, `status`, …) |
| D9 | Info function | `zuqp_info()`, the package name (R1) |
| D10 | Timer | compile DAQP with `-DPROFILING`, so `time_limit` and the time fields work |
| D11 | Bounds | `ms = n` always; `±DAQP_INF` for unbounded variables |
| D12 | Model sense | `qp.sense` aliases `work.sense`; equality status fixed per model |
| D13 | Vendoring pin | superseded by D19 (was: a commit that includes `361ce54`, recorded in `VERSION`; a tag when one covers it) |
| D14 | One-shot path | `setup_daqp_main()` + `daqp_solve()` inline, not `daqp_quadprog()`, to read `n_prox` (from the eliminated problem when elimination ran, D19) |
| D15 | Name | `zuqp`; "DAQP" in the title and description |
| D16 | Duals and `active` (question 2) | DAQP's signed multipliers, bounds then rows; `active` is DAQP's final working set; both `NA` when `success` is `FALSE` and after branch and bound; `qp_solve_quadprog()` converts with `abs()` and `which()` (§5) |
| D17 | Binary constraints (question 3) | the general form as two arguments, `binary =` (variables) and `binary_rows =` (rows of `A`); finite sides and the count `<= n` checked by zuqp; the binary set fixed for a model's life (§6, §7) |
| D18 | `success` (question 4) | `TRUE` for `optimal`, `soft_optimal`, and `optimal_inexact` only with binary constraints; `FALSE` otherwise (§5). Amended 2026-12-28 (zuqp#35, zuqp#37): after a branch and bound on the proximal path, the incumbent's leaf is re-solved, and a result it does not certify is `optimal_inexact` without success; binaries with no curvature are regularised exactly (§8). Amended again 2026-12-28 (zuqp#40): the re-solve's leaf passes D23's check only at `1e-8` (§8). Amended a third time 2026-12-28 (zuqp#40): when the leaf's multipliers do not certify every leaf, the leaves one binary away are solved, and a better one is the point reported, a success only with one binary or when its own multipliers certify every leaf (§8). Amended 2026-12-29 (zuqp#57, zuqp#69): a leaf one binary away that is not known to be no better leaves the incumbent uncertified, and the re-solve's gap has a floor from the costs over the box (§8) |
| D19 | DAQP release (question 5) | v0.12.1 (`08b456a`) under `src/vendor/daqp/` with `src/vendor/PROVENANCE`, no patches, and the amendments it brings (§2, §4, §5, §6, §8 to §12, §14). Noted 2026-12-29 (zuqp#58): zuqp sets the workspace's public `fval_offset`, which is not a patch (§8) |
| D20 | Exactness at the solution (question 6) | snap `x` to every bound in the final working set; an opt-in `polish` setting (§8) |
| D21 | Maros–Mészáros (question 7) | a CRAN tier of 26 CUTE-origin problems plus QPTEST, a CI tier of 72 converted in the job, no QPS reader (§14) |
| D22 | Inputs and the model object (question 8) | the input rules of §6, the model-object rules of §7, `zuqp_invalid_model`, `zuqp_warning`, the shared fields' types (§5, §10) |
| D23 | Small costs (zuqp#31) | an LP whose costs are all below 1 in size is solved with `f` scaled by a power of two, its duals and pruning settings in the caller's units; an optimum of the proximal path without binaries that fails a relative KKT check at `1e-4` is `optimal_inexact` (§5, §8). Amended 2026-12-28 (zuqp#42): a QP whose costs are all below 1 in size, with the automatic `eta_prox`, is given DAQP's automatic `eta` times its largest cost in size, with a floor from `H` and the bounds (§8). Amended 2026-12-28 (zuqp#47): a QP whose off-diagonal entries are all within `zero_tol`, one not 0, and whose `H` and `f` are all below 1 in size is solved with both scaled by the power of two that puts the larger of `max(abs(H))` and `max(abs(f))` in [1, 2), since DAQP would take `H` as diagonal (§8). Amended 2026-12-28 (zuqp#50, zuqp#52): a QP whose every variable has two finite bounds, binaries included, whose `max(abs(f))` is more than 1e7 times `max(abs(diag(H)))` times `max(1, b)`, `b` the largest size of a bound, and whose `eps_prox` is automatic, is given `eps_prox` made positive, so that DAQP solves it by proximal iterations (§8). Amended 2026-12-29 (zuqp#60, zuqp#65, zuqp#66, zuqp#67): every success is checked for primal feasibility at `primal_tol` on the global scale, and a proximal path zuqp forced is polished; an `H` of zeros is scaled as an LP; polish's sign test has no floor; an LP's check is per variable, floored at `1e-11` of the largest term (§8) |

D16 to D22 were decided on 2026-12-26 by the maintainer, from the
expert recommendation: each takes the recommendation recorded under its
question in §17 exactly as written. The evidence (the DAQP source read
and built at v0.12.1, and the probes and counts each recommendation
cites) is in that question's entry.

Reasons where they are not in the section cited:

- D1: DAQP is the only maintained dense active-set QP solver in plain C
  with an MIT licence and no dependencies; qpOASES is C++ and already
  reachable through ROI.
- D5: overloading `qp_solve()` with `solve.QP()`'s conventions (columns
  as constraints, `meq`) would make the native interface worse; a
  separate, exact compatibility function costs little.
- D6: the first draft had zuqp retry once with proximal regularisation
  after a failed factorisation. DAQP's default already does that, in
  the factorisation, before the first solve; a second mechanism on top
  would only differ in its threshold.
- D10: without it `time_limit` is silently ignored, which contradicts
  the one promise the package makes about limits.
- D15: `daqp` was free on CRAN too, but the family prefix is what
  `zu-family.md` asks for, and the library's name belongs in the title
  where search finds it.
- D16 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 2): DAQP's sign is OSQP's `y`, and R's `osqp` returned the
  same numbers on a shared problem. "Nonzero multiplier" would misreport
  `active`, because DAQP zeroes a wrong-signed multiplier and keeps an
  already-met equality in the working set with dual 0. DAQP leaves the
  previous solve's `lam` in place on failure, and `bnb.c` leaves the
  last node's multipliers, not the incumbent's, hence `NA`.
- D17 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 3): one index into "bounds then rows" lets an off-by-`n`
  index hit the wrong constraint silently. DAQP relaxes an infinite
  binary side and reports `optimal`, and changing the binary set of a
  model by a sense update returned the relaxation as `optimal`. 1,800
  one-shot and 651 model solves matched brute-force enumeration.
- D18 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 4): flag 4 has two meanings at v0.12.1
  (`constants.h:114-119`). With binaries and a singular `H` it is
  routine (270 of 300 probe MIQPs, all within 1.6e-8 of the enumerated
  optimum); without them nothing bounds the violation (46% of `x` off by
  more than 1e-3 on pathological scaling). qpsolvers, ROI, JuMP and
  zuprima do not count an inexact result as success.
- D18, amended 2026-12-28 (maintainer, from the expert recommendation
  on zuqp#35; evidence §8). The 1.6e-8 of the 270 probes did not hold
  with small costs: DAQP's branch and bound regularises with fixed
  weights, and its incumbent was off by up to 8.8e-6 of the terms with
  `success = TRUE` (#35), or infeasible past `primal_tol` at large
  bounds (#37). Both come from `daqp_bnb_prox()`'s weights, at their
  two ends, and DAQP stays unpatched (D19). The re-solve certifies the
  incumbent's leaf at one extra continuous solve. Exact regularisation
  gives a binary that has no curvature some of its own, without
  changing the problem. A wrong binary choice is not caught
  (zuqp#40).
- D18, amended again 2026-12-28 (maintainer, from the expert
  recommendation on zuqp#40; evidence §8). The re-solve's leaf passes
  D23's check only at `rho <= 1e-8`, `ZQP_BNB_TOL`, not `1e-4`: its
  point is the one reported and is compared at `1e-8`. Two wrong
  successes of the expert's sweep were inaccurate leaves, not wrong
  binaries, and this catches both with no right result lost. Re-solving
  the neighbouring leaves as well would catch the wrong binaries left,
  at 1.4 to 2.4 times the cost of a branch and bound, and was not
  adopted.
- D18, amended a third time 2026-12-28 (maintainer, from the expert
  recommendation on zuqp#40; evidence §8). The two wrong successes left,
  case 238 of the sweep and a Klee–Minty case, had right leaves and wrong
  binaries, each with a better leaf one flip away. The leaf's
  multipliers bound every other leaf, so the leaves one flip away are
  solved only when that bound leaves them open, in one warm workspace.
  Both wrong successes go, no right result is lost, and a branch and
  bound on the proximal path takes 1.16 to 1.67 times as long in the
  median. A variant that solved the neighbours only when the re-solve
  ran below the incumbent was free, but left case 238 a wrong success.
- D19 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 5): only v0.12.1 redoes a failed `daqp_update_ldp()`
  before the next solve, and the shared native-code rule asks for a
  stable release under `src/vendor/`. It supersedes D13. The Windows
  build and glibc's `clock_gettime` under `-std=c99` are measured by the
  vendoring stage (§9).
- D20 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 6): zuactglm needs coefficients to 1e-9 and the zero and
  bound pattern exactly from a singular-`H` QP; snapping and polish give
  both, as §8 records.
- D21 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 7): only the CUTE-origin problems have a licence that
  allows redistribution, and a QPS reader would make zuqp a parser of
  untrusted files.
- D22 (2026-12-26; maintainer, from the expert recommendation; evidence
  §17 question 8): `solve.QP()` accepts `nearPD()`'s `Matrix` result, so
  a drop-in must too; DAQP crashes on an `H` update of an LP model, and a
  restored external pointer is null.
- D23 (2026-12-27; maintainer, from the expert recommendation on
  zuqp#31; evidence §8). DAQP's absolute stop test made a third of the
  expert's sweep "optimal" at the wrong point. A power of two is the one
  scaling that changes no bit of the solution. The check covers what
  scaling cannot reach: a semidefinite `H` with small costs in its null
  space, and subnormal costs. Both remedies stay outside DAQP (D19).
  `eta_prox = 1e-12`, the workaround #31 suggested, was withdrawn: it
  fails at smaller costs and stops at the iteration limit on larger
  ones.
- D23, amended 2026-12-28 (maintainer, from the expert recommendation
  on zuqp#42; evidence §8). A QP's proximal stop bounds the
  stationarity residual by `eta` in absolute terms too
  (`daqp_prox.c:211`), so with costs near `1e-6` a third of the expert's
  sweep of semidefinite QPs was "optimal" at the wrong point, and the
  check passed them: their `rho` overlapped the right results', so no
  threshold could. Making `eta` relative to the costs is a setting
  DAQP already has, it leaves positive definite QPs and LPs to the bit,
  and it fixed every case with no right result lost. Scaling `H` and
  `f` together, the other candidate, fixed them too but changes what
  DAQP solves for every such QP, and costs more. Withdrawn #31's fixed
  `eta_prox` is not this: the tolerance is relative, with a floor.
- D23, amended again 2026-12-28 (maintainer, from the expert
  recommendation on zuqp#47; evidence §8). DAQP's test of a diagonal
  `H` is absolute (`utils.c:420`), so an `H` whose off-diagonal entries
  are all within `zero_tol` was solved as its diagonal, with success,
  and the check never ran. Scaling `H` and `f` together by a power of two
  changes no bit of the solution, reaches only those problems, and
  passes DAQP's absolute pivot test too (`utils.c:49`), which a relative
  diagonal test upstream would not. The expert's rule scaled `max|H_ij|`
  alone into [1, 2); measured, it turned 11 right results of a family
  with costs of order 1 into successes off the constraints, so the
  costs bound `k` too, and that family is left as it was. Reported
  upstream as darnstrom/daqp#318.
- D23, amended a third time 2026-12-28 (maintainer, from the expert
  recommendation on zuqp#50 and zuqp#52; evidence §8). When the costs
  dwarf `H` over its box, DAQP's LDP loses `x` to cancellation, about
  `1e-14` times their ratio, on its Cholesky path as on its diagonal
  one, and the check never runs. A positive `eps_prox` is a setting
  DAQP already has: it moves those problems to the proximal path, where
  the check and the re-solve run, and leaves every other problem to the
  bit. Binaries are included because the binary twin failed the same
  way. The threshold, 1e7, is the smallest of those measured that lost
  no right value; above it `x` can still be off in flat directions,
  which a retry on DAQP's usual path first would halve at the cost of a
  second solve, and was not adopted.
  DAQP stays unpatched (D19); the evidence is on darnstrom/daqp#313.

## 17. Open questions

Question 9, added 2026-12-27, is open, for after 0.1.0. Question 1 was
settled by §2. Questions 2 to 8 carry an
expert's recommendation of 2026-12-26 (DAQP read and built at v0.12.1,
`08b456a`); on 2026-12-26 the maintainer accepted all seven exactly as
written, as D16 to D22 (§16), and their amendments are in the sections
each names. The entries below are kept as the record of the question
and the evidence.

1. **ROI plugin in 0.1.0?** ROI users would reach zuqp with no code
   change. Recommended: after 0.1.0, as a separate small package.
   Settled by §2, which lists it under "Later, when asked".
2. **Duals' convention.** DAQP signs multipliers by active side;
   `quadprog` returns non-negative `Lagrangian`. Keep DAQP's in
   `qp_solve()` and convert only in `qp_solve_quadprog()`? Recommended:
   yes; the `qp_solve()` stage records the sign DAQP uses for each side.
   **Decided 2026-12-26 as D16** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** keep DAQP's signed multipliers, bounds
   then rows, so that `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]`
   is zero: negative when the lower side is active, positive for the
   upper side, either sign for an equality (OSQP's `y`; R's `osqp`
   returned the same numbers on a shared problem). Define `active` as
   DAQP's final working set, not "nonzero multiplier": DAQP zeroes a
   wrong-signed multiplier, and an equality the unconstrained solution
   already meets is in the working set with dual 0. In
   `qp_solve_quadprog()`, `Lagrangian = abs(duals[n + seq_len(q)])` and
   `iact = which(active[n + seq_len(q)])`, `0L` when empty, as
   quadprog's `iact[1:0]` gives. `duals` and `active` are `NA` when
   `success` is `FALSE` (DAQP leaves the previous solve's `lam` in
   place) and after branch and bound (`bnb.c` leaves the last node's
   multipliers, not the incumbent's). quadprog's own equality
   multipliers can come out negative, so the oracle compares those up
   to sign. Confidence: high on sign, order and conversion; medium-high
   on `active` as the working set.
3. **Binary constraints' scope.** Expose only `x_i ∈ {0, 1}` (bounds),
   or general `A x ∈ {bl, bu}`? Recommended: general, as DAQP has it,
   with the bound case as the documented example.
   **Decided 2026-12-26 as D17** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** the general form, as two arguments:
   `binary =` takes variable indices or a logical vector of length `n`
   (`x_i ∈ {lower_i, upper_i}`, `{0, 1}` when neither side is given),
   and a new `binary_rows =` takes rows of `A` (`A_i x ∈ {bl_i, bu_i}`),
   instead of one index into "bounds then rows", where an off-by-`n`
   index silently hits the wrong constraint. zuqp checks that both sides
   are finite (DAQP relaxes an infinite side and reports `optimal`) and
   that `length(binary) + length(binary_rows) <= n` (DAQP's setup
   returns −6 past it). In a model the binary set is fixed at creation:
   DAQP builds it once at setup, and changing it by a sense update
   returned the relaxation as `optimal`; `qp_update()` may change the
   sides only. 1,800 one-shot and 651 model solves matched brute-force
   enumeration. Confidence: high on DAQP's behaviour, medium on the
   spelling.
4. **Is `optimal_inexact` a success?** DAQP's flag 4 means a constraint
   is violated by more than `primal_tol` after cycling. Counting it as
   success matches "a usable `x` came back"; counting it as failure
   matches "exactly as quadprog users expect". Recommended: success,
   with the status visible, until the Maros–Mészáros runs
   show how often it occurs.
   **Decided 2026-12-26 as D18** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** `success` is `TRUE` for `optimal`,
   `soft_optimal`, and `optimal_inexact` only on a problem with binary
   constraints; `FALSE` for `optimal_inexact` without them, for
   `feasible` and for every negative code. At v0.12.1 flag 4 has two
   meanings (`constants.h:114-119`): on a branch and bound with a
   singular `H` it is routine (270 of 300 probe MIQPs, all within
   1.6e-8 of the enumerated optimum), and without binaries it means DAQP
   found its own point out of tolerance, with nothing bounding the
   violation (rare: none in 6,000 random degenerate trials, 46% of `x`
   off by more than 1e-3 on pathological scaling). qpsolvers, ROI and
   JuMP do not count an inexact result as success, and zuprima's
   `success` requires the violation within tolerance. `status ==
   "optimal"` stays the strict test. Confidence: medium.
5. **Which DAQP to vendor, and where.** D13 and §9 were written against
   `361ce54`; DAQP has since tagged v0.11.0 to v0.12.1, and the shared
   native-code rule asks for a stable release under `src/vendor/`.
   **Decided 2026-12-26 as D19** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** vendor the latest release, v0.12.1
   (`08b456a`), under `src/vendor/daqp/` with `src/vendor/PROVENANCE`:
   11 `.c` and 13 `.h` files (`presolve.c` is new; `multistage.{c,h}`
   left out, it needs BLASFEO), no patches (the only stdio is an unused
   `<stdio.h>` include; `nm -u` lists the allocators, `memcpy`,
   `memmove`, `memset`, `sqrt` and `clock_gettime`), clean under clang
   21 and gcc 16 with `-std=c99 -Wall -Wextra -pedantic`. Only v0.12.1
   redoes a failed `daqp_update_ldp()` before the next solve (earlier,
   the next solve returns `optimal` for the previous problem), and it
   reports inconsistent duplicate equalities as infeasible instead of
   −6. Accepting it brings these amendments: branch and bound works with
   a singular `H` and with `H = NULL` (§2, §6, §10, §14 lose the
   `nonconvex` refusal and test); a new exit flag 3, `CONSTRAINED_POINT`
   (§5); setup and update return −1 for `bl > bu`, `0·x = 1` and
   inconsistent equalities, a status and not a `zuqp_setup_error` (§5,
   §10); a new `presolve` setting, 19 fields in all, which reruns on
   every update of a binary model (§5, §15); `iter_limit` bounds each
   relaxation, not the tree, so only `time_limit` and the pruning
   tolerances stop a branch and bound (§11); `nodes` counts proximal
   iterations without binaries; `regularised` must read `n_prox` from
   the eliminated problem when equality elimination ran (D14, §8, wrong
   at `361ce54` too); free with `free_daqp_workspace()` then
   `free_daqp_ldp()`, and zero the workspace before setup (§12).
   Re-vendor at release boundaries, or out of cycle for a fix that
   changes a result. Confidence: high on the pin; medium on the
   amendments; low on Windows (`utils.h` includes `<windows.h>` under
   `PROFILING`) and on glibc's `clock_gettime` under `-std=c99`, which
   the vendoring stage measures.
6. **Exactness at the solution.** zuactglm will use zuqp as a second
   oracle for its penalised inner problem (lasso, ridge and bounds;
   coefficients to 1e-9, the zero and bound pattern exactly), which as a
   QP has a singular `H`. §8 is silent on accuracy on the proximal path
   and on whether `x` lands exactly on an active bound.
   **Decided 2026-12-26 as D20** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** set `x` exactly to the bound for every
   bound in DAQP's final working set ("snap"), read `active` from that
   working set, and add an opt-in `polish` setting that re-solves the
   free block with the original `H`. zuactglm then writes the split form
   β = p − q with `qp_settings(primal_tol = 1e-12, polish = TRUE)`. DAQP
   forms `x` from the dual, so an active bound is missed by up to
   3.8e-12 (exact on 54 of 905 binding bounds; quadprog 220); the
   proximal stop test is absolute, so harder problems missed 1e-9 by up
   to 9.5e-7 at default settings, and tightening `eta_prox` produced
   false `unbounded` exits; with polish the worst error was 4.4e-13 on
   185 problems at four scales. Snapping moves `x` by less than
   `primal_tol`, documented, and does not change the problem. An
   unbounded LP returns `unbounded` after one iteration. Confidence:
   medium-high; polish was tested on working sets of bounds only.
7. **How Maros–Mészáros comes in.** §14 names the set; its licence and
   form are open, and DAQP's documentation names no subset (its CI uses
   qpbenchmark's dense subset).
   **Decided 2026-12-26 as D21** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** two tiers and no QPS reader, so zuqp
   parses no files and is not `untrusted-input`. The CRAN tier ships a
   generated fixture of 26 small problems (about 36 KB), only those of
   CUTE origin, whose SIF versions are BSD-3-Clause (`ralna/SIF`, the
   notice in `inst/COPYRIGHTS`), plus the paper's QPTEST. The CI tier
   converts the 72 dense problems (n ≤ 1000) of
   `qpsolvers/maros_meszaros_qpbenchmark` at a pinned commit inside the
   job. Reference objectives come from the OPT column of Maros's
   `00README.QP` (8 digits; HS268 and S268 are listed at 5.7e-7 where
   the optimum is 0), with scaled KKT residuals beside them. The set as
   a whole has no licence, so nothing else is redistributed. DAQP at
   `361ce54` solved 70 of the 72 and called QCAPRI and QFORPLAN
   infeasible, wrongly (Clarabel solves both), so the CI tier starts
   with an expected-failure list. DAQP's Julia test generator, which
   builds QPs with a known solution and a chosen condition number (MIT),
   is a better extra oracle than more of the set. Confidence: high on
   the facts, medium on the licence reading.
8. **Input and object details §5 leaves open.**
   **Decided 2026-12-26 as D22** (maintainer, from the expert
   recommendation).
   **Expert recommendation:** accept double and integer matrices and
   vectors and any `Matrix` object (dimensions checked before
   `as.matrix()`; `solve.QP()` takes `nearPD()`'s result); refuse
   logical matrices, data frames and a plain vector for `A`. `A = NULL`
   and a zero-row `A` both mean no rows; bounds of length 1 are recycled;
   `NA` and `NaN` are refused everywhere ("use ±Inf"); in `qp_update()`
   `NULL` means unchanged. `x` is named from `colnames(H)`, else
   `names(f)`; `qp_solve_quadprog()` stays unnamed, as quadprog is.
   `f = NULL` means zero and reaches DAQP as a zero vector (a model set
   up with a null `f` ignores later `f` updates). The model is a classed
   list around a bare external pointer; `qp_update()` returns
   `invisible(m)`; copies share the workspace, which is documented, and
   0.1.0 has no copy function; a restored model raises
   `zuqp_invalid_model` (a `zuqp_invalid_argument`), checked in C before
   any dereference; `qp_update(H =)` on an LP model is refused (DAQP
   crashes there). The active set is kept after every status: warm
   solves after `infeasible` and after iteration limits matched cold
   solves. Warnings inherit `zuqp_warning`, as zuprima's do, so §10's
   root applies to errors. For zuprima, §5 states the four shared
   fields' types and lengths: `x` double of length `n` (`NA` when there
   is no solution), `value` double of length 1, `status` a string and
   `success` a logical, neither ever `NA`. Confidence: medium on
   `Matrix` input and names, high on the rest.
9. **Pass `factorized = TRUE`'s factor to DAQP directly?** For after
   0.1.0; added 2026-12-27. `qp_solve_quadprog(factorized = TRUE)` forms
   `D` from `J` (§5) and DAQP factors it again, which loses what forming
   `D` loses. DAQP v0.12.1 has an undocumented `problem_type = 2` that
   takes the Cholesky factor `R` itself, packed by rows
   (`utils.c:33-39`, `utils.c:217`, `eq_elim.c:43-45`). In the expert's
   probe it gave an error of about 1e-14 at `cond(D) = 1e14`, where the
   rebuilt `D` reaches the iteration limit. Open: whether to rely on an
   undocumented mode, how it meets presolve, equality elimination and
   models, and what the tests would compare it with.

## 18. Roadmap

The stages, their exit criteria and their issues live in
[roadmap.md](roadmap.md).

## 19. Acceptance criteria for v0.1.0

1. Builds everywhere from package sources alone; `R CMD check
   --as-cran` clean on every CI leg; `R_init_zuqp` the only export.
2. Agrees with `quadprog` on the random-problem oracle and returns its
   exact list shape from `qp_solve_quadprog()`.
3. Every DAQP exit flag at the pinned release maps to a documented
   status; no solve outcome raises an error.
4. `time_limit` terminates a solve on every CI platform.
5. The warm-start target of §15 is met and recorded.
6. Every mapping row of §6 has a test.
7. `src/vendor/PROVENANCE` matches the vendored files' hashes.

## 20. What this RFC does not decide

- Whether zuqp should grow sparse support by vendoring a second solver.
  It should not; sparse belongs to `osqp`, `piqp` and `clarabel`.
- Whether zuqp replaces `quadprog` for its reverse dependencies. That
  is their maintainers' choice; zuqp makes it a rename.

## 21. Changes in the 2026-10-13 revision

Corrections after re-reading the DAQP source at `361ce54`:

- **Timer.** DAQP's timer, and with it `time_limit`, `solve_time` and
  `setup_time`, exist only under `-DPROFILING`. The first draft assumed
  they were always present. D10 adds the flag; §11, §13, §14 and §19
  test it.
- **Settings defaults.** `iter_limit` is 10,000 (not 1,000),
  `eps_prox` is −1e-6 meaning automatic (not 0), `time_limit` is 0
  meaning none (not `Inf`). `eq_reduction`, `rel_subopt`, `abs_subopt`
  and `fval_bound` were missing.
- **Exit flags.** `FEASIBLE` (5), `SOFT_OPTIMAL` (2) and
  `OVERDETERMINED_INITIAL` (−6) were not mapped; §5 now maps all twelve
  with their codes and adds an `unknown` fallback.
- **Bounds.** "`ms = n` (or the bounded count)" was wrong: the first
  `ms` constraints bound the first `ms` variables, so `ms` is always
  `n` (D11).
- **Equalities.** Set explicitly as `ACTIVE + IMMUTABLE`, as DAQP's
  docs do, instead of relying on bound-equality detection.
- **Warm starts.** The active set survives an update of `H` or `A`
  only when the problem's sense array is the workspace's own (D12);
  that fixes a row's equality status for a model's life. Models are
  not equality-reduced automatically.
- **PSD `H`.** DAQP already regularises automatically; the zuqp-side
  retry and `notes` field are replaced by a `regularised` result
  field (D6, D14).
- **Binary constraints** need a positive definite `H`; with proximal
  iterations DAQP returns `NONCONVEX`.
- **Vendoring.** Ten C files, not eleven; `v0.10.3` lacks the
  `FEASIBLE` flag and five later commits, so the pin is a commit (D13).
  `daqp_update_ldp()` lives in `utils.h`, not `api.h`.
- **quadprog shape.** `iterations` is a length-two vector and `iact`
  is ordered by addition in `quadprog`; both differences are now
  documented.
- **Name.** Resolved to `zuqp` (D15); both names were free on CRAN.
- **Open questions** renumbered; whether `optimal_inexact` counts as
  success is now question 4.

## 22. Changes in the 2026-12-26 revision

The maintainer accepted the expert recommendations on open questions 2
to 8 exactly as written, recorded as D16 to D22 (§16, §17):

- **Duals and `active`** (D16): DAQP's signs kept, `active` the final
  working set, both `NA` without success or after branch and bound;
  quadprog's `Lagrangian` and `iact` derived from them (§5).
- **Binary constraints** (D17): `binary =` for variables and a new
  `binary_rows =` for rows; finite sides, a count of at most `n`, and a
  binary set fixed per model (§5, §6, §7, §10, §11).
- **`success`** (D18): `optimal_inexact` counts only with binary
  constraints (§5).
- **DAQP v0.12.1** (D19, superseding D13): `src/vendor/daqp/` and
  `PROVENANCE`; branch and bound with a singular `H` and with
  `H = NULL`, so the `nonconvex` refusal and its test are gone; exit
  flag 3; −1 from setup and update is a status; `presolve`, 19 settings
  in all; `iter_limit` per relaxation; `nodes` without binaries;
  `regularised` from the eliminated problem; the free order and a
  zeroed workspace (§2, §4, §5, §6, §9 to §12, §14, §15, §19).
- **Exactness** (D20): `x` snapped to active bounds and an opt-in
  `polish` setting (§5, §8).
- **Maros–Mészáros** (D21): a CRAN tier and a CI tier, no QPS reader
  (§14).
- **Inputs and the model object** (D22): accepted types, `NA`, `NULL`
  and naming rules, the model object's behaviour, `zuqp_invalid_model`,
  `zuqp_warning`, and the shared fields' types (§5, §6, §7, §10).

Review prepared with assistance from generative AI.
