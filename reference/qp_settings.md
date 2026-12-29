# Settings for DAQP

Every field of DAQP's `DAQPSettings` at the bundled release, under
DAQP's name and with the default `daqp_default_settings()` gives it
(design section 5), and one setting of zuqp's own, `polish`. The first
eleven are the ones most problems need; the rest tune DAQP's numerics.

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
  fval_bound = Inf,
  presolve = 1L,
  polish = FALSE,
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

  The iteration at which a solve stops with status `"iteration_limit"`;
  in a branch and bound it bounds each relaxation, not the tree. A whole
  number from 1 to `.Machine$integer.max`.

- time_limit:

  Seconds after which a solve stops with status `"time_limit"`, checked
  every 32 iterations, and in a branch and bound every 32 nodes, where a
  limit reached with an integer-feasible point is the status
  `"feasible"`; `0` or `Inf` for no limit. A number, at least 0.

- eps_prox:

  Proximal regularisation of a singular `H`: negative for automatic,
  with `abs(eps_prox)` as its size, which regularises a singular `H`
  only; `0` for none, so that a singular `H` is refused at setup
  (`zuqp_setup_error`, status `"nonconvex"`); positive to regularise
  every solve, a positive definite `H` included. A linear program is
  always solved by proximal-point iterations. zuqp makes an automatic
  one positive for a QP whose every variable is boxed and whose costs
  dwarf `H` (see
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md),
  "Exactness"). A finite number.

- eq_reduction:

  Elimination of equality constraints before the solve: `0` when DAQP
  judges it worthwhile, `1` always, `-1` never.

- rel_subopt, abs_subopt:

  Relative and absolute suboptimality a branch and bound may accept when
  it prunes: it stops at a point whose objective is within
  `abs_subopt + rel_subopt * abs(J)` of the optimum, `J` the incumbent's
  objective in the caller's terms, in fewer nodes, and reports it
  `"optimal"`. Numbers, at least 0.

- fval_bound:

  An upper bound on the objective `J(x) = x'Hx/2 + f'x`, in the caller's
  terms: a result whose `J` is above it is `"infeasible"`, with `x` `NA`
  and `success = FALSE`; at the bound itself it stands. zuqp checks it
  on the point found, after the solve, so it does not prune a branch and
  bound. A number or `Inf`, the default, no bound; `Inf` is stored as
  DAQP's infinity, `1e30`, and any value from `1e30` up is no bound.

- presolve:

  Whether to presolve a problem with binary constraints: `1` or `TRUE`,
  `0` or `FALSE`. A model with binary constraints is presolved again at
  each update.

- polish:

  zuqp's own: whether to polish a solution by solving the KKT system of
  its working set with the original `H` (see "Semidefinite problems and
  polish"). `TRUE` or `FALSE`.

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

  Tolerance of the proximal-point iterations, whose stop bounds the
  stationarity residual by it: negative for automatic. A finite number.
  DAQP's automatic value is `1e-6`, or `0.1 * dual_tol` when `dual_tol`
  is not its default and that is smaller, and it is absolute. For a QP
  whose costs are all below 1 in size, zuqp passes DAQP that value times
  `max(abs(f))` instead, so that the stop is relative to the costs;
  times `1e-10 * max(abs(diag(H)))` times the largest finite bound of a
  variable (or 1) when that is larger, so that rounding in `H x` cannot
  keep the stop out of reach; and leaves it to DAQP when that is 1 or
  more (#42). An LP's costs are scaled instead. A value you set is used
  as it is.

- rho_soft, w_soft:

  Quadratic and linear weights of soft constraints, which zuqp does not
  yet expose: `rho_soft` a number above 0, `w_soft` at least 0.

## Value

A list of class `zuqp_settings`: the 19 fields in `DAQPSettings`'s
order, integers for `cycle_tol`, `iter_limit`, `eq_reduction` and
`presolve` and doubles for the rest, then `polish`, a logical.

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

## Semidefinite problems and polish

A singular `H`, and a linear program (`H = NULL`), are solved by
proximal-point iterations, which DAQP stops on an absolute test: on a
problem whose terms are small the solution can be further from the
optimum than `primal_tol`. `polish = TRUE` then solves the KKT system of
the final working set once more, with the original `H`: the free
variables and the multipliers of the active rows, with every active
bound held at its side. The polished point replaces DAQP's only when it
is still feasible to within `primal_tol`, its multipliers have their
sides' signs, and its KKT residual is no larger; otherwise the result is
DAQP's own. It is applied to every successful solve without binary
constraints, costs time cubic in the number of free variables and active
rows, and is never applied after a branch and bound, whose final working
set is not the solution's (D16, D20).

## Examples

``` r
qp_settings()$primal_tol
#> [1] 1e-06
qp_settings(iter_limit = 50, time_limit = Inf)$time_limit
#> [1] 0
qp_settings(primal_tol = 1e-12, polish = TRUE)$polish
#> [1] TRUE
```
