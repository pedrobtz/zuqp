# Settings for DAQP

Every field of DAQP's `DAQPSettings` at the bundled release, under
DAQP's name and with the default `daqp_default_settings()` gives it
(design section 5). The first ten are the ones most problems need; the
rest tune DAQP's numerics.

## Usage

``` r
qp_settings(
  primal_tol = 1e-06,
  dual_tol = 1e-12,
  iter_limit = 10000L,
  time_limit = 0,
  eps_prox = -1e-06,
  eq_reduction = 0L,
  rel_subopt = 0,
  abs_subopt = 0,
  fval_bound = 1e+30,
  presolve = 1L,
  zero_tol = 1e-11,
  pivot_tol = 1e-08,
  progress_tol = 1e-14,
  cycle_tol = 10L,
  eta_prox = -1,
  rho_soft = 1e-06,
  sing_tol = 3.7e-11,
  refactor_tol = 1e-09,
  w_soft = 0
)
```

## Arguments

- primal_tol:

  Tolerance on constraint violation: a constraint is satisfied when it
  is violated by at most this much. A number, at least 0.

- dual_tol:

  Tolerance on the sign of a multiplier. A number, at least 0.

- iter_limit:

  The iteration at which a solve stops with status `"iteration_limit"`.
  A whole number from 1 to `.Machine$integer.max`.

- time_limit:

  Seconds after which a solve stops with status `"time_limit"`, checked
  every 32 iterations; `0` or `Inf` for no limit. A number, at least 0.

- eps_prox:

  Proximal regularisation of a singular `H`: negative for automatic,
  with `abs(eps_prox)` as its size; `0` for none; positive to regularise
  every solve. A finite number.

- eq_reduction:

  Elimination of equality constraints before the solve: `0` when DAQP
  judges it worthwhile, `1` always, `-1` never.

- rel_subopt, abs_subopt:

  Relative and absolute suboptimality a branch and bound may accept when
  it prunes. Numbers, at least 0.

- fval_bound:

  An upper bound on the objective: a solve whose objective passes it
  stops as `"infeasible"`. A number or `Inf`, which is taken as DAQP's
  infinity, `1e30`.

- presolve:

  Whether to presolve a problem with binary constraints: `1` or `TRUE`,
  `0` or `FALSE`.

- zero_tol:

  What DAQP treats as zero. A number, at least 0.

- pivot_tol, sing_tol, refactor_tol:

  Pivot thresholds of DAQP's LDL factorisation: below `pivot_tol` a
  constraint may be swapped out, below `sing_tol` the working set is
  singular, below `refactor_tol` it is factorised again. Numbers, at
  least 0.

- progress_tol:

  The least decrease of the objective that counts as progress, for
  DAQP's cycling guard. A number, at least 0.

- cycle_tol:

  Iterations without progress before DAQP treats the solve as cycling. A
  whole number from 0 to `.Machine$integer.max`.

- eta_prox:

  Tolerance of the proximal-point iterations: negative for automatic. A
  finite number.

- rho_soft, w_soft:

  Quadratic and linear weights of soft constraints, which zuqp does not
  yet expose: `rho_soft` a number above 0, `w_soft` at least 0.

## Value

A list of class `zuqp_settings` with the 19 fields in `DAQPSettings`'s
order: integers for `cycle_tol`, `iter_limit`, `eq_reduction` and
`presolve`, doubles for the rest.

## Details

Three defaults differ from what a quadprog user might expect:
`eps_prox = -1e-6` means *automatic* proximal regularisation of a
singular `H` (a positive value forces it, `0` turns it off);
`time_limit = 0` means no limit (`Inf` is taken as `0`); and
`iter_limit` counts as DAQP counts: a solve that reports `k` iterations
needs `iter_limit` of at least `k + 1`, and stops with status
`"iteration_limit"` otherwise.

The defaults are those of the code, `daqp_default_settings()` in DAQP's
`src/api.c`, which the package's tests read from C. DAQP's settings page
gives `progress_tol` as `1e-6`; the code uses `1e-14`
([zuqp#21](https://github.com/pedrobtz/zuqp/issues/21)).

## Examples

``` r
qp_settings()$primal_tol
#> [1] 1e-06
qp_settings(iter_limit = 50, time_limit = Inf)$time_limit
#> [1] 0
```
