# Solve the problem a model holds

Solves the problem a
[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md)
holds, as updated by
[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md),
starting from the working set the last solve left. The working set is
kept after every status, so a solve after `"infeasible"` or
`"iteration_limit"` starts from where that one stopped (D22), and
solving again after an iteration limit goes on towards the optimum.

## Usage

``` r
qp_solve_model(m)
```

## Arguments

- m:

  A model, from
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md).

## Value

A `zuqp_result`, as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
describes it. `setup_time` is 0, as DAQP set the model up in
[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md),
unless this solve set it up itself, after a setup DAQP had found
infeasible.

## Details

The result is the same as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
gives for the same problem, to within DAQP's tolerances; only
`iterations` differs, as the solve starts warm.

## See also

[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md),
[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md).

## Examples

``` r
m <- qp_model(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = -Inf, bu = 1)
qp_solve_model(m)
#> <zuqp_result> optimal (success)
#>   x           0.5 0.5
#>   value       -0.75
#>   active      1 of 3 constraints
#>   iterations  2
```
