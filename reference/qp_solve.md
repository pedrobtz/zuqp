# Solve a quadratic program

Minimises `1/2 x' H x + f' x` subject to `lower <= x <= upper` and
`bl <= A x <= bu`, with DAQP's dual active-set method (design sections 5
and 6). A row or a bound with equal sides is an equality.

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
  flag this version of zuqp does not know.

- `success`: `TRUE` for `"optimal"` and `"soft_optimal"`, `FALSE`
  otherwise; never `NA`. `status == "optimal"` is the strict test.

- `duals`: DAQP's multipliers, bounds first then the rows of `A`:
  negative when the lower side is active, positive when the upper side
  is, either sign for an equality, so that
  `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]` is zero. `NA` when
  `success` is `FALSE`.

- `active`: a logical vector in the same order, `TRUE` for the
  constraints in DAQP's final working set. An equality the unconstrained
  solution already meets is active with a dual of 0. `NA` with `duals`.

- `regularised`: `TRUE` when DAQP used proximal-point iterations, as for
  a singular `H` or a linear program.

- `iterations`, `nodes`: DAQP's counts, integers; without binary
  constraints `nodes` counts proximal-point iterations.

- `solve_time`, `setup_time`: seconds, from DAQP's timer.

- `code`: DAQP's exit flag, an integer.

## Details

A problem with no solution is an answer, not an error: `status` and
`success` say what happened. `qp_solve()` raises an error, of class
`zuqp_invalid_argument`, only for invalid input, and of class
`zuqp_setup_error` when DAQP refuses to set the problem up for a reason
other than infeasibility.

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
smaller than `primal_tol` that does not change the problem (D20).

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
```
