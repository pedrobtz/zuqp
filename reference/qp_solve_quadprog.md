# Solve a quadratic program from quadprog's interface

Takes the arguments of
[`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
and returns its list, so that code written for quadprog moves over with
a rename. It minimises `1/2 x' Dmat x - dvec' x` subject to
`t(Amat) %*% x >= bvec`, the first `meq` columns of `Amat` as
equalities, and solves it with DAQP, as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
does, at the default
[`qp_settings()`](https://pedrobtz.github.io/zuqp/reference/qp_settings.md).

## Usage

``` r
qp_solve_quadprog(Dmat, dvec, Amat, bvec, meq = 0)
```

## Arguments

- Dmat:

  The matrix of the quadratic term, `n` by `n`, symmetric and positive
  definite (or semidefinite); a numeric matrix or any `Matrix` object,
  such as the result of
  [`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html).

- dvec:

  The vector of the linear term, of length `n`; note the sign: the
  objective has `- dvec' x`.

- Amat:

  The constraint matrix, `n` by `q`, one column per constraint.

- bvec:

  The constraints' right-hand sides, of length `q`; zeros when left out.

- meq:

  The number of equalities, the first `meq` columns of `Amat`: a whole
  number from 0 to `q`.

## Value

A list, as
[`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
returns:

- `solution`: the solution, a double vector of length `n`, unnamed.

- `value`: the objective at `solution`.

- `unconstrained.solution`: `solve(Dmat, dvec)`, or `NA` when `Dmat` is
  not positive definite.

- `iterations`: an integer vector, DAQP's iterations and `NA`.

- `Lagrangian`: the multipliers of the `q` constraints, never negative.

- `iact`: the active constraints, in ascending order; `0` when none is.

## Differences from quadprog

The result has quadprog's fields, names, types and lengths. Where DAQP
and quadprog work differently, the values differ as follows (design
section 5):

- `iterations` is DAQP's count followed by `NA`: DAQP does not count the
  constraints it drops, quadprog's second number.

- `iact` lists the active columns in ascending order, not in the order
  quadprog added them. It is `0` when no column is active, and `NA` when
  `Amat` has no columns, as in quadprog.

- `Lagrangian` is the size of each multiplier. quadprog's sign for an
  equality's multiplier is either; zuqp's is never negative.

And some inputs are taken or refused where quadprog does otherwise:

- `Dmat` must be symmetric to `1e-10` relative to its largest entry, as
  `H` must in
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md);
  quadprog reads only its upper triangle.

- A logical matrix and a `meq` that is not a whole number are refused;
  quadprog converts them.

- A `bvec` entry of `-Inf` is a column that bounds nothing; quadprog
  refuses it. `NA`, `NaN` and `Inf` are refused by both.

- A positive semidefinite `Dmat` is solved, as
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  solves it, with `unconstrained.solution` `NA`, since there is no
  unique one; quadprog refuses any `Dmat` that is not positive definite.
  An indefinite `Dmat` is an error of class `zuqp_setup_error`.

- There is no `factorized` argument: pass `Dmat` itself.

## Errors

Where quadprog stops because the constraints are inconsistent,
`qp_solve_quadprog()` raises an error of class `zuqp_infeasible`.
Invalid input is an error of class `zuqp_invalid_argument`. When DAQP
ends with any other status that is not a solution (`"unbounded"`, for a
semidefinite `Dmat`, or an iteration limit), the error is of class
`zuqp_error` and its message names the status. All inherit `zuqp_error`.

## See also

[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md),
whose result has the status, the signed duals and DAQP's working set.

## Examples

``` r
# ?quadprog::solve.QP's example.
Dmat <- diag(3)
dvec <- c(0, 5, 0)
Amat <- matrix(c(-4, -3, 0, 2, 1, 0, 0, -2, 1), 3, 3)
bvec <- c(-8, 2, 0)
qp_solve_quadprog(Dmat, dvec, Amat, bvec = bvec)
#> $solution
#> [1] 0.4761905 1.0476190 2.0952381
#> 
#> $value
#> [1] -2.380952
#> 
#> $unconstrained.solution
#> [1] 0 5 0
#> 
#> $iterations
#> [1]  3 NA
#> 
#> $Lagrangian
#> [1] 0.0000000 0.2380952 2.0952381
#> 
#> $iact
#> [1] 2 3
#> 

# Inconsistent constraints are an error, as in quadprog.
try(qp_solve_quadprog(diag(1), 1, cbind(1, -1), c(1, 0)))
#> Error in qp_solve_quadprog(diag(1), 1, cbind(1, -1), c(1, 0)) : 
#>   The constraints are inconsistent: no point meets them all.
```
