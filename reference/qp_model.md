# A model for a sequence of nearby problems

`qp_model()` sets DAQP up once for a problem of
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)'s
form and keeps its workspace.
[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
then changes `f`, the bounds, the sides of the rows, `H` or `A` in
place, and
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md)
solves the problem the model holds, starting from the working set the
last solve left: after a small change DAQP usually needs a few
iterations (design section 7). This warm start is the case zuqp is built
to make fast.

## Usage

``` r
qp_model(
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

  The linear term, a vector of length `n`, or `NULL` for zero. A model
  made with `f = NULL` takes later updates of `f`.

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

A list of class `zuqp_model`, to pass to
[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
and
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md).

## Details

A model is a list of class `zuqp_model` around an external pointer to
DAQP's workspace, which C owns and frees when the last copy of the model
is garbage collected. Copies of a model (`m2 <- m`) share the workspace:
an update through one is seen by every copy, and there is no copy
function. A model does not survive
[`saveRDS()`](https://rdrr.io/r/base/readRDS.html) or
[`save()`](https://rdrr.io/r/base/save.html): one restored from a file
has no workspace, and every function given it raises an error of class
`zuqp_invalid_model` (a `zuqp_invalid_argument`); build it again with
`qp_model()`.

What a model keeps for its life:

- its dimensions:
  [`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
  takes `H`, `A` and the vectors only at the sizes the model was made
  with;

- which bounds and rows are equalities (equal sides): an update that
  would make an equality an inequality, or the reverse, is refused, as
  keeping them is what keeps the warm start valid;

- which bounds and rows are binary (`binary`, `binary_rows`): an update
  may move their sides, which must stay finite, and DAQP presolves the
  problem again when `presolve` is on;

- whether it is a linear program: a model made with `H = NULL` takes no
  update of `H` (DAQP cannot add one,
  [zuqp#19](https://github.com/pedrobtz/zuqp/issues/19));

- its settings, `x`'s names (from `colnames(H)`, else `names(f)`), and
  that it is not equality-reduced unless `settings` has
  `eq_reduction = 1`.

`qp_model()` validates its arguments as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
does, and raises the same errors: `zuqp_invalid_argument` for invalid
input, `zuqp_setup_error` when DAQP refuses the problem for a reason
other than infeasibility, and `zuqp_alloc_error` when the model's memory
or DAQP's cannot be allocated. A problem DAQP finds infeasible as it
sets it up (such as `0 x = 1`) still makes a model: its solves report
`"infeasible"` until an update DAQP accepts.

## See also

[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md),
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md).

## Examples

``` r
# Three assets, weights that sum to one, each between 0 and 0.6, solved
# for a sequence of expected returns.
Sigma <- matrix(c(0.040, 0.006, 0.004,
                  0.006, 0.090, 0.010,
                  0.004, 0.010, 0.160), nrow = 3)
mu <- c(0.05, 0.08, 0.12)
m <- qp_model(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
              lower = 0, upper = 0.6)
for (shift in c(0, 0.01, 0.02)) {
  qp_update(m, f = -(mu + shift * c(1, 0, -1)))
  print(qp_solve_model(m)$x)
}
#> [1] 0.1453267 0.3822188 0.4724544
#> [1] 0.2916033 0.3290274 0.3793693
#> [1] 0.4378799 0.2758359 0.2862842
m
#> <zuqp_model> 3 variables, 1 row of A
#>   equalities  1
#>   solves      3, the last optimal
```
