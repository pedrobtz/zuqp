# Print a model

A `zuqp_model` prints what it holds without solving it: its dimensions,
whether it is a linear program, how many bounds and rows are equalities,
and how many times it has been solved, with the last status. A model
restored from a file prints as invalid.

## Usage

``` r
# S3 method for class 'zuqp_model'
format(x, ...)

# S3 method for class 'zuqp_model'
print(x, ...)
```

## Arguments

- x:

  A `zuqp_model`, from
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md).

- ...:

  Ignored.

## Value

[`format()`](https://rdrr.io/r/base/format.html): a character vector,
one element per line. [`print()`](https://rdrr.io/r/base/print.html):
`x`, invisibly.

## Examples

``` r
m <- qp_model(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = 1, bu = 1)
m
#> <zuqp_model> 2 variables, 1 row of A
#>   equalities  1
#>   solves      0
qp_solve_model(m)
#> <zuqp_result> optimal (success)
#>   x           0.5 0.5
#>   value       -0.75
#>   active      1 of 3 constraints
#>   iterations  1
format(m)
#> [1] "<zuqp_model> 2 variables, 1 row of A"
#> [2] "  equalities  1"                     
#> [3] "  solves      1, the last optimal"   
```
