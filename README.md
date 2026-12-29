
<!-- README.md is generated from README.Rmd. Please edit that file -->

# zuqp

<!-- badges: start -->

[![R-CMD-check](https://github.com/pedrobtz/zuqp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/pedrobtz/zuqp/actions/workflows/R-CMD-check.yaml)
[![coverage](https://raw.githubusercontent.com/pedrobtz/zuqp/gh-pages/badges/coverage.svg)](https://github.com/pedrobtz/zuqp/actions/workflows/coverage.yaml)
<!-- badges: end -->

`zuqp` solves small dense convex quadratic programs (QPs), including
mixed-binary ones, with the [DAQP](https://github.com/darnstrom/daqp)
solver, which it bundles.

- It takes bounds, two-sided linear constraints, equalities and binary
  constraints, with a positive semidefinite Hessian (so linear programs
  too).
- A model keeps the solver’s workspace, so a sequence of nearby problems
  is solved warm.
- `qp_solve_quadprog()` takes the arguments of `quadprog::solve.QP()`
  and returns its result.

## Installation

Install zuqp from r-universe:

``` r
install.packages("zuqp", repos = c("https://pedrobtz.r-universe.dev", "https://cloud.r-project.org"))
```

Or install the development version from GitHub:

``` r
# install.packages("pak")
pak::pak("pedrobtz/zuqp")
```

## Usage

`qp_solve()` minimises ½ xᵀHx + fᵀx. Here three portfolio weights sum to
one (`bl == bu` makes an equality) and each lies between 0 and 0.6.

``` r
library(zuqp)

Sigma <- matrix(c(0.040, 0.006, 0.004,
                  0.006, 0.090, 0.010,
                  0.004, 0.010, 0.160), nrow = 3)
mu <- c(0.05, 0.08, 0.12)
A <- matrix(1, 1, 3)

res <- qp_solve(Sigma, -mu, A = A, bl = 1, bu = 1,
                lower = rep(0, 3), upper = rep(0.6, 3))
res$status
#> [1] "optimal"
res$x
#> [1] 0.1453267 0.3822188 0.4724544
```

With `binary`, the named variables take only 0 or 1. This picks exactly
two of the three assets.

``` r
pick <- qp_solve(Sigma, -mu, A = A, bl = 2, bu = 2, binary = 1:3)
pick$status
#> [1] "optimal"
pick$x
#> [1] 1 0 1
```

The package does more, and Get started shows it.

## Learn more

- [Get started](https://pedrobtz.github.io/zuqp/articles/zuqp.html):
  statuses, the `quadprog` interface and warm-started models.
- [Changelog](https://pedrobtz.github.io/zuqp/news/index.html): what
  each version does, in detail.
- [Reference](https://pedrobtz.github.io/zuqp/reference/index.html):
  every function and setting.

For large sparse problems, use `osqp`, `piqp` or `clarabel` instead.
