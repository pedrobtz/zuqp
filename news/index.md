# Changelog

## zuqp 0.0.0.9000

- Development version, on its way to 0.1.0
  ([\#4](https://github.com/pedrobtz/zuqp/issues/4)).

- zuqp bundles DAQP v0.12.1, Daniel Arnström’s dual active-set solver,
  unpatched, under `src/vendor/daqp/`.
  [`zuqp_info()`](https://pedrobtz.github.io/zuqp/reference/zuqp_info.md)
  reports zuqp’s version and DAQP’s release, commit and patches
  ([\#6](https://github.com/pedrobtz/zuqp/issues/6)).

- [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  solves a dense convex quadratic program with bounds, two-sided linear
  constraints and equalities, and returns a `zuqp_result`: the solution,
  its objective, a status for every DAQP exit flag, `success`, the
  multipliers and DAQP’s final working set
  ([\#7](https://github.com/pedrobtz/zuqp/issues/7)). A problem with no
  solution is a status, not an error. `x` is set exactly to every bound
  in the final working set.

- [`qp_settings()`](https://pedrobtz.github.io/zuqp/reference/qp_settings.md)
  takes all 19 of DAQP’s settings, under DAQP’s names and with its
  defaults ([\#7](https://github.com/pedrobtz/zuqp/issues/7)).

- Invalid input is an error of class `zuqp_invalid_argument`, and a
  setup DAQP refuses for a reason other than infeasibility one of class
  `zuqp_setup_error`; both inherit `zuqp_error`. Above 5,000 variables
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  warns with class `zuqp_large_problem`; past 46,339 it refuses, as
  DAQP’s sizes are `int`
  ([\#7](https://github.com/pedrobtz/zuqp/issues/7),
  [\#26](https://github.com/pedrobtz/zuqp/issues/26)).
