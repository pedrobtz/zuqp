# Solve a quadratic program

Minimises `1/2 x' H x + f' x` subject to `lower <= x <= upper` and
`bl <= A x <= bu`, with DAQP's dual active-set method (design sections 5
and 6). A row or a bound with equal sides is an equality. `H` may be
singular, or `NULL` for a linear program, and some bounds and rows may
be binary: they take one of their two sides, by DAQP's branch and bound.

## Usage

``` r
qp_solve(
  H,
  f,
  A = NULL,
  bl = NULL,
  bu = NULL,
  lower = NULL,
  upper = NULL,
  binary = NULL,
  binary_rows = NULL,
  settings = qp_settings()
)
```

## Arguments

- H:

  The quadratic term, an `n` by `n` symmetric positive semidefinite
  matrix, or `NULL` for a linear program.

- f:

  The linear term, a vector of length `n`, or `NULL` for zero.

- A:

  The constraint matrix, with `n` columns and one row per constraint, or
  `NULL` for none.

- bl, bu:

  The lower and upper sides of the rows of `A`, vectors of length
  `nrow(A)` or 1; `NULL` is `-Inf` and `Inf`.

- lower, upper:

  Bounds on `x`, vectors of length `n` or 1; `NULL` is `-Inf` and `Inf`.

- binary:

  The binary variables: indices from 1 to `n`, a logical vector of
  length `n`, or `NULL` for none. See "Binary constraints".

- binary_rows:

  The binary rows of `A`: indices from 1 to `nrow(A)`, a logical vector
  of length `nrow(A)`, or `NULL` for none.

- settings:

  DAQP's settings, from
  [`qp_settings()`](https://pedrobtz.github.io/zuqp/reference/qp_settings.md).

## Value

A list of class `zuqp_result`:

- `x`: the solution, a double vector of length `n`, `NA` when there is
  none; named from `colnames(H)`, else `names(f)`.

- `value`: the objective at `x`, a double, `NA` with `x`.

- `status`: what happened, a string, never `NA`: `"optimal"`,
  `"infeasible"`, `"unbounded"`, `"iteration_limit"`, `"time_limit"`,
  `"cycling"`, `"optimal_inexact"`, `"nonconvex"`,
  `"overdetermined_initial"`, `"feasible"`, `"soft_optimal"`,
  `"constrained_point"`, `"unsupported"`, or `"unknown"` for an exit
  flag this version of zuqp does not know. `"optimal_inexact"` is
  DAQP's, or zuqp's when DAQP's optimum fails its KKT check (see
  "Exactness") or the checks of a branch and bound's incumbent (see
  "Binary constraints").

- `success`: `TRUE` for `"optimal"` and `"soft_optimal"`, and for
  `"optimal_inexact"` on a problem with binary constraints, where a
  singular `H` makes it routine, unless zuqp's checks gave that status;
  `FALSE` otherwise, `"feasible"` included; never `NA`.
  `status == "optimal"` is the strict test.

- `duals`: DAQP's multipliers, bounds first then the rows of `A`:
  negative when the lower side is active, positive when the upper side
  is, either sign for an equality, so that
  `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]` is zero. `NA` when
  `success` is `FALSE`, and after a branch and bound.

- `active`: a logical vector in the same order, `TRUE` for the
  constraints in DAQP's final working set. An equality the unconstrained
  solution already meets is active with a dual of 0. `NA` with `duals`.

- `regularised`: `TRUE` when DAQP used proximal-point iterations, as for
  a singular `H` or a linear program. It can be `FALSE` for a singular
  `H` whose binaries with no curvature, once given some, leave none
  singular (see "Binary constraints").

- `iterations`, `nodes`: DAQP's counts, integers; with binary
  constraints `nodes` counts the branch and bound's nodes and
  `iterations` those of every relaxation, and without them `nodes`
  counts proximal-point iterations.

- `solve_time`, `setup_time`: seconds, from DAQP's timer.

- `code`: DAQP's exit flag, an integer.

## Details

A problem with no solution is an answer, not an error: `status` and
`success` say what happened. `qp_solve()` raises an error, of class
`zuqp_invalid_argument`, only for invalid input; of class
`zuqp_setup_error` when DAQP refuses to set the problem up for a reason
other than infeasibility; and of class `zuqp_alloc_error` when DAQP
could not allocate the memory the problem needs.

## Inputs

`H` and `A` may be double or integer matrices, or any `Matrix` object
(such as the result of
[`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html)); their
dimensions are checked before they are converted. Logical matrices, data
frames and a plain vector for `A` are refused. `f` and the bounds are
double or integer vectors; bounds of length 1 are recycled. `NA` and
`NaN` are refused everywhere: an unbounded side is `-Inf` or `Inf`, and
a finite side must be smaller in size than DAQP's infinity, `1e30`. `H`
must be symmetric to `1e-10` relative to its largest entry, and is then
symmetrised.

`H = NULL` makes a linear program, which needs `f`; `f = NULL` with an
`H` is a zero linear term. `A = NULL` and an `A` with no rows both mean
no general constraints. Above 5,000 variables `qp_solve()` warns, with
class `zuqp_large_problem`: DAQP is dense, and `osqp` suits large sparse
problems better.

## Exactness

DAQP forms `x` from its dual, so a bound in the final working set is met
only to rounding. zuqp sets `x` exactly to every such bound, a change
smaller than `primal_tol` that does not change the problem (D20); after
a branch and bound, which leaves no working set of its own, it sets each
binary bound within `primal_tol` of a side to that side. A singular `H`
or a linear program is solved by proximal-point iterations, whose stop
test is absolute, so a problem whose terms are small can be further from
its optimum than the tolerances suggest; `qp_settings(polish = TRUE)`
solves the final working set again with the original `H`.

Small costs are where that test fails outright (D23). A linear program
whose costs are all below 1 in size is given to DAQP with `f` times the
power of two that puts `max(abs(f))` between 1 and 2, which changes no
bit of `x`; `duals` are divided by it, and `fval_bound` and `abs_subopt`
multiplied by it, so that every number reported or set is in the units
of the problem as given. And when the proximal iterations end with DAQP
calling the result optimal, without binary constraints, zuqp checks the
KKT conditions: the largest entry of
`H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]`, over the largest term
it sums, must be at most `1e-4`. A result that fails is
`"optimal_inexact"`, with `x` and without success, and `code` stays
DAQP's 1. A semidefinite `H` with small costs in its null space is the
case scaling cannot reach.

Costs that dwarf `H` are the opposite case (D23, zuqp#50). When
`max(abs(f))` is more than `1e7` times `max(abs(diag(H)))` times the
largest size of a bound (and 1), every variable has two finite bounds,
binaries included, and `eps_prox` is automatic, DAQP is given `eps_prox`
made positive: it then solves the problem by proximal-point iterations,
`regularised` is `TRUE`, and the check above applies. In a direction
where `H` is far flatter than `abs(eps_prox)`, `x` can be off while the
value is right.

## Binary constraints

`binary` names variables and `binary_rows` names rows of `A`, by index
or as a logical vector, and each one named takes its lower or its upper
side and nothing between: `x[i]` is `lower[i]` or `upper[i]`, and
`A[i, ] %*% x` is `bl[i]` or `bu[i]`. A binary variable with neither
bound given takes 0 or 1; otherwise both sides must be finite, for DAQP
would relax an infinite one. Together they name at most `n` bounds and
rows, the most DAQP's branch and bound takes. `H` may be singular, or
`NULL` for a mixed-integer linear program.

A branch and bound reports no `duals` or `active`, since its final
working set is not the solution's; `nodes` counts the nodes it explored,
and `iter_limit` bounds each relaxation, not the tree. Only `time_limit`
and the pruning settings `abs_subopt` and `rel_subopt` stop it early: a
limit reached with an integer-feasible point is the status `"feasible"`,
and a solution within the pruning tolerances of the optimum is
`"optimal"`. `fval_bound` is checked on the point found, after the tree,
and does not prune it.

With a singular `H` or a linear program, DAQP's branch and bound
regularises the problem with fixed weights and branches on that, so its
incumbent can be off the optimum, or break a bound or a row by more than
`primal_tol`. zuqp solves the incumbent's leaf again, every binary fixed
at its side, as a continuous problem, and reports that point. When the
leaf's optimum is better than the incumbent by more than `1e-8` of the
objective's terms (`sum(abs(f * x)) + sum(abs(H * outer(x, x))) / 2`),
or the leaf fails the check of "Exactness", the result is
`"optimal_inexact"` without success, and `code` stays DAQP's.

The leaf's multipliers then bound every other leaf. When they cannot
rule out a better one, zuqp solves each leaf one binary away that they
leave open, and a better one is the point reported: a success with one
binary or when its own multipliers rule out every other leaf, and
`"optimal_inexact"` without success otherwise. A better leaf two or more
binaries away is not searched for.

A binary variable whose row and column of `H` are zero is given the term
`delta / 2 * (x - lower) * (x - upper)`, with `delta` the largest
diagonal entry of `H`. It is 0 at both sides, so the problem is the
same; `value`, `fval_bound` and the pruning tolerances are in the
caller's terms.

## Examples

``` r
# Three assets: weights that sum to one, each between 0 and 0.6.
Sigma <- matrix(c(0.040, 0.006, 0.004,
                  0.006, 0.090, 0.010,
                  0.004, 0.010, 0.160), nrow = 3)
mu <- c(0.05, 0.08, 0.12)
res <- qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
                lower = 0, upper = 0.6)
res$x
#> [1] 0.1453267 0.3822188 0.4724544
res$status
#> [1] "optimal"

# No solution is a status, not an error.
qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
         lower = 0, upper = 0.3)$status
#> [1] "infeasible"

# A knapsack: take each item or not, at most 165 in weight, the most
# profit.
w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
res <- qp_solve(NULL, -profit, A = matrix(w, 1), bl = -Inf, bu = 165,
                binary = 1:10)
res$x
#>  [1] 1 1 1 1 0 1 0 0 0 0
-res$value
#> [1] 309
```
