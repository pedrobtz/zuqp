# zuqp 0.0.0.9000

* Development version, on its way to 0.1.0
  ([#4](https://github.com/pedrobtz/zuqp/issues/4)).

* zuqp bundles DAQP v0.12.1, Daniel Arnström's dual active-set solver,
  unpatched, under `src/vendor/daqp/`. `zuqp_info()` reports zuqp's
  version and DAQP's release, commit and patches (#6).

* `qp_solve()` solves a dense convex quadratic program with bounds,
  two-sided linear constraints and equalities, and returns a
  `zuqp_result`: the solution, its objective, a status for every DAQP exit
  flag, `success`, the multipliers and DAQP's final working set (#7). A
  problem with no solution is a status, not an error. `x` is set exactly
  to every bound in the final working set.

* `qp_settings()` takes all 19 of DAQP's settings, under DAQP's names and
  with its defaults (#7).

* `qp_solve_quadprog()` takes `quadprog::solve.QP()`'s arguments and
  returns its list, so code written for quadprog moves over with a rename
  (#8). It stops with class `zuqp_infeasible` where `solve.QP()` stops on
  inconsistent constraints. Its help page lists where it differs: `iact`
  in ascending order, `NA` as the second `iterations`, no `factorized`,
  and a semidefinite `Dmat` solved.

* `qp_model()`, `qp_update()` and `qp_solve_model()` solve a sequence of
  nearby problems warm (#9). A model keeps DAQP's workspace, and each
  solve starts from the working set the last one left, also after
  `infeasible` and an iteration limit. `qp_update()` changes `f`, the
  bounds, the sides of the rows, `H` or `A` in place and returns the
  model invisibly; copies of a model share it. A model keeps its
  dimensions and its equalities for its life, and one made with
  `H = NULL` takes no `H`; an update that would change them is refused
  with the model left as it was. A model made with `f = NULL` takes later
  updates of `f`, which DAQP alone would ignore (zuqp#20), and an update
  DAQP refuses is formed again before each solve, so the solve reports
  on the updated problem. A model restored by `readRDS()` is an error of
  class `zuqp_invalid_model`.

* Invalid input is an error of class `zuqp_invalid_argument`, and a setup
  DAQP refuses for a reason other than infeasibility one of class
  `zuqp_setup_error`; both inherit `zuqp_error`. Above 5,000 variables
  `qp_solve()` warns with class `zuqp_large_problem`; past 46,339 it
  refuses, as DAQP's sizes are `int` (#7, #26).
