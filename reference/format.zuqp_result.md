# Print a result of qp_solve()

A `zuqp_result` prints as a summary: the status, then the solution, its
objective, how many constraints are in DAQP's final working set, the
iterations, and whether DAQP regularised the problem. The status names
DAQP's exit flag when it is `"unknown"`, and when it is
`"optimal_inexact"` because DAQP's optimum failed one of zuqp's checks:
the KKT check, or after a branch and bound the re-solve of its incumbent
(see
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)).
The times are left out, so that what prints does not change between
runs. Numbers are formatted with
[`format()`](https://rdrr.io/r/base/format.html), so R's `digits` and
`OutDec` options apply. The result itself is the list
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
describes.

## Usage

``` r
# S3 method for class 'zuqp_result'
format(x, digits = max(3L, getOption("digits") - 3L), ...)

# S3 method for class 'zuqp_result'
print(x, ...)
```

## Arguments

- x:

  A `zuqp_result`, from
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md).

- digits:

  The significant digits for numbers.

- ...:

  For [`print()`](https://rdrr.io/r/base/print.html), passed on to
  [`format()`](https://rdrr.io/r/base/format.html), so that
  `print(x, digits = 3)` shows three digits; any other argument is
  ignored.

## Value

[`format()`](https://rdrr.io/r/base/format.html): a character vector,
one element per line. [`print()`](https://rdrr.io/r/base/print.html):
`x`, invisibly.

## Examples

``` r
res <- qp_solve(diag(2), c(-1, -1), lower = 0, upper = 0.5)
res
#> <zuqp_result> optimal (success)
#>   x           0.5 0.5
#>   value       -0.75
#>   active      2 of 2 constraints
#>   iterations  3
format(res)
#> [1] "<zuqp_result> optimal (success)"  "  x           0.5 0.5"           
#> [3] "  value       -0.75"              "  active      2 of 2 constraints"
#> [5] "  iterations  3"                 
```
