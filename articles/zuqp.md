# Get started with zuqp

zuqp solves small dense quadratic programs: minimise ½ xᵀHx + fᵀx
subject to bounds and linear constraints. This page solves one portfolio
problem three ways: on its own, through quadprog’s interface, and as a
model updated in a loop.

``` r

library(zuqp)
```

Every section uses the same three assets: a covariance matrix and
expected returns.

``` r

Sigma <- matrix(c(0.040, 0.006, 0.004,
                  0.006, 0.090, 0.010,
                  0.004, 0.010, 0.160), nrow = 3)
mu <- c(0.05, 0.08, 0.12)
```

## Solve one problem

[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
takes `H` and `f`, the rows of `A` with their two sides `bl` and `bu`,
and bounds on `x` as bounds rather than as rows. Here the weights sum to
one (`bl == bu` makes an equality) and each lies between 0 and 0.6.

``` r

res <- qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
                lower = rep(0, 3), upper = rep(0.6, 3))
res$x
#> [1] 0.1453267 0.3822188 0.4724544
res$value
#> [1] -0.06727109
res$status
#> [1] "optimal"
```

## Statuses, not errors

A problem with no solution is an answer, not a failure of the call:
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
reports it in `status` and `success` and errors only for invalid input.
With every weight capped at 0.3, the weights cannot sum to one.

``` r

bad <- qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
                lower = rep(0, 3), upper = rep(0.3, 3))
bad$status
#> [1] "infeasible"
bad$success
#> [1] FALSE
```

## Coming from quadprog

[`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md)
takes `solve.QP()`’s arguments and returns its list, so moving code over
is a rename. Constraints are the columns of `Amat`, the first `meq` of
them equalities.

``` r

qp <- qp_solve_quadprog(Sigma, mu,
                        Amat = cbind(1, diag(3), -diag(3)),
                        bvec = c(1, rep(0, 3), rep(-0.6, 3)), meq = 1)
qp$solution
#> [1] 0.1453267 0.3822188 0.4724544
qp$iact
#> [1] 1
```

It is the problem
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
solved above, so the solutions agree. Two fields differ from quadprog’s
by design: `iact` lists the active constraints in ascending order, and
`iterations` has `NA` where quadprog counts the constraints it dropped.

## Repeated solves start warm

A model keeps DAQP’s workspace between solves, so after
[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
changes `f` or a bound the next solve starts from the last active set.
This is the case zuqp is built to make fast.

``` r

m <- qp_model(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
              lower = rep(0, 3), upper = rep(0.6, 3))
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

[`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
changes the model in place, and every copy of `m` sees the change. A
model saved with [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) does
not keep its workspace: rebuild it with
[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md)
after reading it back.

## Where next

Every function and setting is in the
[reference](https://pedrobtz.github.io/zuqp/reference/index.html).
