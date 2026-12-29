# Changelog

## zuqp 0.1.0

- First release ([\#4](https://github.com/pedrobtz/zuqp/issues/4)).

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
  defaults ([\#7](https://github.com/pedrobtz/zuqp/issues/7)), and
  `polish`, zuqp’s own
  ([\#10](https://github.com/pedrobtz/zuqp/issues/10)).

- [`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md)
  takes
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)’s
  arguments and returns its list, so code written for quadprog moves
  over with a rename ([\#8](https://github.com/pedrobtz/zuqp/issues/8)).
  It stops with class `zuqp_infeasible` where `solve.QP()` stops on
  inconsistent constraints. Its help page lists where it differs: `iact`
  in ascending order, `NA` as the second `iterations`, and a
  semidefinite `Dmat` solved. `factorized = TRUE` takes `Dmat` as
  `R^-1`, reading its upper triangle as `solve.QP()` does; zuqp forms
  `D` from it, so the accuracy is DAQP’s on `D`. `factorized` must be
  `TRUE` or `FALSE`
  ([\#32](https://github.com/pedrobtz/zuqp/issues/32)).

- [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md),
  [`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
  and
  [`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md)
  solve a sequence of nearby problems warm
  ([\#9](https://github.com/pedrobtz/zuqp/issues/9)). A model keeps
  DAQP’s workspace, and each solve starts from the working set the last
  one left, also after `infeasible` and an iteration limit.
  [`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
  changes `f`, the bounds, the sides of the rows, `H` or `A` in place
  and returns the model invisibly; copies of a model share it. A model
  keeps its dimensions and its equalities for its life, and one made
  with `H = NULL` takes no `H`; an update that would change them is
  refused with the model left as it was. A model made with `f = NULL`
  takes later updates of `f`, which DAQP alone would ignore (zuqp#20),
  and an update DAQP refuses is formed again before each solve, so the
  solve reports on the updated problem. A model restored by
  [`readRDS()`](https://rdrr.io/r/base/readRDS.html) is an error of
  class `zuqp_invalid_model`.

- [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  and
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md)
  take binary constraints
  ([\#10](https://github.com/pedrobtz/zuqp/issues/10)): `binary` names
  variables and `binary_rows` rows of `A`, by index or as a logical
  vector, and each takes one of its two sides, `{0, 1}` for a variable
  with no bounds, by DAQP’s branch and bound. `H` may be singular, or
  `NULL` for a mixed-integer LP. Both sides must be finite, and together
  they name at most `n` bounds and rows; a model keeps its binary set
  and takes updates of the sides. After a branch and bound `duals` and
  `active` are `NA`, `optimal_inexact` counts as a `success`, a limit
  reached with an integer-feasible point is the status `feasible`, and
  each binary is set exactly to its side.

- `qp_settings(polish = TRUE)`, zuqp’s own setting, solves the final
  working set of a semidefinite problem or an LP again with the original
  `H`, and keeps the result only when it is feasible, its multipliers
  have the right signs and its KKT residual is no larger
  ([\#10](https://github.com/pedrobtz/zuqp/issues/10)). On zuactglm’s
  split-form lasso problems it gives the coefficients to 1e-9 where
  DAQP’s proximal stop test leaves them further off. `eps_prox`’s three
  meanings (automatic, forced, off) are documented as measured.

- An LP whose costs are small is solved at its optimum
  ([\#31](https://github.com/pedrobtz/zuqp/issues/31)). DAQP stops its
  proximal iterations on an absolute test. With costs near `1e-6` and
  below, it used to report a point that is not optimal as `"optimal"`.
  An LP whose costs are all below 1 in size is now given to DAQP scaled
  by a power of two, which changes no bit of `x`. `duals`, `fval_bound`
  and `abs_subopt` stay in the units of the problem as given. An optimum
  DAQP reaches by proximal iterations, without binary constraints, is
  also checked against the KKT conditions relative to the problem’s
  terms. One that fails the check, such as a semidefinite QP with small
  costs, is `"optimal_inexact"` with `success = FALSE`, and `code` stays
  1.

- A branch and bound with a singular `H`, or of a mixed-integer LP, no
  longer reports a point that is off its optimum, or that violates a
  bound or a row, as a success
  ([\#35](https://github.com/pedrobtz/zuqp/issues/35),
  [\#37](https://github.com/pedrobtz/zuqp/issues/37)). DAQP regularises
  such a problem with fixed weights and branches on that. With small
  costs its incumbent was biased, and with a wide box it could break a
  constraint by more than `primal_tol`. zuqp now solves the incumbent’s
  leaf again, every binary fixed at its side, as a continuous problem,
  and reports that point. When the leaf’s optimum is better by more than
  1e-8 of the objective’s terms, or the leaf cannot be solved to D23’s
  check, the result is `"optimal_inexact"` with `success = FALSE`, and
  `code` stays DAQP’s. A binary with no curvature in `H` is given some,
  through a term that is 0 at both of its sides, so the problem is
  unchanged; `value` and `fval_bound` stay the caller’s, and
  `regularised` can then be `FALSE`. The re-solve costs one continuous
  solve, about 0.03 ms at 20 variables. It checks the incumbent’s leaf;
  the choice of leaf is checked too since
  [\#40](https://github.com/pedrobtz/zuqp/issues/40) (below).

- The re-solve of a branch and bound’s leaf now passes D23’s KKT check
  only when it is good to 1e-8 of the problem’s terms, not 1e-4
  ([\#40](https://github.com/pedrobtz/zuqp/issues/40)). Its point is the
  one reported, and with costs near 1e-6 a leaf solved to 1e-4 could be
  16% or more of the value off and still come back as a success. Such a
  result is now `"optimal_inexact"` with `success = FALSE`. In a sweep
  of 300 random MIQPs, 2 of the 3 wrong successes left go, and no right
  result loses its success.

- A QP whose `H` has off-diagonal entries no larger than `1e-11` is
  solved at its optimum
  ([\#47](https://github.com/pedrobtz/zuqp/issues/47)). DAQP takes such
  an `H` as diagonal, an absolute test, and solved its diagonal instead,
  with success: for `H = [[2, 1], [1, 2]] * 1e-11` it reported
  `(0.5, 0.5)` where the optimum is `(1/3, 1/3)`. When every entry of
  `H` and `f` is below 1 in size too, zuqp now gives DAQP both times the
  power of two that puts the largest of them between 1 and 2, and
  reports the objective and the duals in your units, exactly. In the
  families of tiny `H` and `f` that found it, every result is right at
  every scale. Every other problem is solved as before, to the bit. A QP
  with costs of 1 or more and a tiny `H` is not reached. DAQP’s test is
  reported upstream as darnstrom/daqp#318.

- A QP whose costs dwarf a tiny `H`, every variable boxed, is solved at
  its optimum ([\#50](https://github.com/pedrobtz/zuqp/issues/50)), and
  so is a branch and bound of one
  ([\#52](https://github.com/pedrobtz/zuqp/issues/52)). DAQP forms `x`
  from differences of numbers of size `max(abs(f)) / H`, and for a
  positive definite `H` times 1e-10 with costs of order 1 it returned
  points off their constraints, or off the optimum, as `"optimal"`; with
  binaries, 89 of 90 such MIQPs were wrong successes. When `max(abs(f))`
  is more than 1e7 times `max(abs(diag(H)))` times the largest size of a
  bound (and 1), every variable has two finite bounds and `eps_prox` is
  automatic, zuqp now gives DAQP that `eps_prox` made positive, so that
  it solves the problem by proximal-point iterations, which D23’s check
  and the re-solve of a branch and bound then cover. `regularised` is
  `TRUE` for these. In the families that found it, every result is right
  at every scale down to `H` times 1e-100. Every other problem is solved
  as before, to the bit, and an `eps_prox` you set is used as it is. In
  directions where `H` is far flatter than 1e-6, `x` can be off while
  the value is right.

- A branch and bound on the proximal path now checks its choice of
  binaries, not only the leaf it chose
  ([\#40](https://github.com/pedrobtz/zuqp/issues/40)). When the
  re-solve of the incumbent’s leaf passes, its multipliers bound every
  other leaf; when they cannot rule out a better one, zuqp solves the
  leaves one binary away that they leave open. A better one is the point
  reported: a success with one binary, or when its own multipliers rule
  out every other leaf, and `"optimal_inexact"` with `success = FALSE`
  otherwise. In the sweeps that found it, the last two wrong successes
  go (a Klee–Minty cube now reaches `(0, 0, 1e7)`), and no right result
  loses its success. Such a branch and bound takes 1.2 to 1.7 times as
  long in the median; a positive definite `H` and problems without
  binaries are untouched.

- A QP with a singular `H` whose costs are small is solved at its
  optimum ([\#42](https://github.com/pedrobtz/zuqp/issues/42)). DAQP’s
  automatic `eta_prox` stops the proximal iterations when the
  stationarity residual is below `1e-6`, an absolute amount as large as
  such costs themselves, so with costs near `1e-6` it reported points up
  to 356% of the value off as `"optimal"`, and D23’s check passed them.
  For a QP whose costs are all below 1 in size and whose `eta_prox` is
  automatic, zuqp now gives DAQP that tolerance times `max(abs(f))`,
  with a floor from `H` and the bounds, also for a model’s updates and a
  branch and bound’s re-solved leaf. In the sweep that found it, the 33
  wrong successes of 100 such solves go, and no right result is lost.
  Positive definite QPs, LPs and QPs with `max(abs(f))` of 1 or more are
  solved as before, to the bit. Solves at those costs take longer, since
  DAQP now converges: 1.3 to 1.7 times as long at costs of 1e-6 and 12
  to 41 times at 1e-9, in the median over 20 to 200 variables. An
  `eta_prox` you set is used as it is.

- A boxed problem with a semidefinite `H` is no longer reported
  `"unbounded"` ([\#56](https://github.com/pedrobtz/zuqp/issues/56),
  [\#61](https://github.com/pedrobtz/zuqp/issues/61)). DAQP v0.12.1
  returned that status when a variable without curvature was fixed, or
  blocked after a model’s bounds update, with a cost pushing it off its
  side:
  `qp_solve(diag(c(0, 1)), c(-0.3, 0), lower = c(1, -3), upper = c(1, 3))`
  and its model, its
  [`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md)
  call, and every re-solved leaf of such a branch and bound. zuqp now
  solves once more when DAQP says `"unbounded"`, from where the first
  solve stopped, and reports that solve, with both solves’ iterations. A
  problem that is unbounded is still reported so.

- A branch and bound whose one-flip check could not solve a leaf no
  longer certifies its incumbent
  ([\#57](https://github.com/pedrobtz/zuqp/issues/57)). A leaf DAQP did
  not solve, or one that failed the leaf’s check, was skipped, and the
  incumbent was a success even when that leaf was better; it is now
  `"optimal_inexact"` without success, unless a leaf is known to be
  better or every leaf is known not to be. A leaf that passes D23’s own
  check and is far worse than the incumbent counts as not better.

- An optimum where `f` and `H x` are both 0 is a success
  ([\#62](https://github.com/pedrobtz/zuqp/issues/62)). D23’s check
  measured the stationarity against the multipliers alone there, so a
  model updated to `f = 0` was `"optimal_inexact"` at its optimum.

- A branch and bound’s incumbent at the origin is certified however the
  re-solve rounds ([\#69](https://github.com/pedrobtz/zuqp/issues/69)).
  Its gap was measured against the objective’s terms at the two points,
  both 0 there, so rounding of 1e-14 decided the success; the scale now
  has a floor from the costs over the box.

- [`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md)’s
  `unconstrained.solution` is `NA` for a `Dmat` that is singular to
  rounding ([\#64](https://github.com/pedrobtz/zuqp/issues/64)), where
  it was of order 1e14. `Dmat` is taken as positive definite when the
  smallest pivot of its Cholesky factor, squared, is above `1e-12` of
  its largest diagonal entry. An error from
  [`chol()`](https://rdrr.io/r/base/chol.html) other than its refusal is
  raised, not turned into `NA`.

- `rel_subopt` and `abs_subopt` are relative to the caller’s objective
  in a branch and bound whose binaries have no curvature and sides other
  than 0 and 1 ([\#58](https://github.com/pedrobtz/zuqp/issues/58)).
  DAQP pruned against its own objective, the caller’s less the
  regularisation’s constant, and accepted incumbents past the allowance:
  -2.7 for a knapsack whose optimum is -6.3 at `rel_subopt = 0.01`.

- `fval_bound` bounds the objective `x'Hx/2 + f'x` as given
  ([\#59](https://github.com/pedrobtz/zuqp/issues/59)). DAQP compared it
  with an objective of its own, so problems whose optimum is below the
  bound came back `"infeasible"`, and the old default `1e30` was a real
  bound at large costs (`qp_solve(matrix(1), 0, lower = 2e15)`). zuqp
  now checks the bound on the point found: above it the result is
  `"infeasible"` with `x` `NA`. It no longer prunes a branch and bound.
  The default is `Inf`.

- A success meets its bounds and rows to `primal_tol`
  ([\#60](https://github.com/pedrobtz/zuqp/issues/60)). With costs that
  dwarf `H`, DAQP’s proximal path stopped at points that broke a row by
  far more, as `"optimal"`; such a result is now `"optimal_inexact"`
  without success, and a solve that zuqp itself sends down the proximal
  path is polished.

- A solve whose `H` is indefinite is a `zuqp_setup_error` on the
  proximal path too
  ([\#63](https://github.com/pedrobtz/zuqp/issues/63)). DAQP refuses one
  only with `eps_prox = 0`, and solved others, Maros–Mészáros VALUES
  among them, as `"optimal"`.

- An `H` of zeros is treated as an LP’s for small costs
  ([\#65](https://github.com/pedrobtz/zuqp/issues/65)), polish’s sign
  test is relative to the problem’s own terms at any scale
  ([\#66](https://github.com/pedrobtz/zuqp/issues/66)), and an LP’s
  optimality check is per variable, so a cost of `1e-6` beside one of 1
  is checked in its own units
  ([\#67](https://github.com/pedrobtz/zuqp/issues/67)).

- Exact regularisation keeps a binary’s cost at extreme scales in
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  ([\#68](https://github.com/pedrobtz/zuqp/issues/68)): `diag(1e17, 0)`
  lost a cost of 1. A model keeps the old regularisation, a recorded
  limit.

- A failed allocation inside DAQP no longer returns a wrong answer as a
  success ([\#38](https://github.com/pedrobtz/zuqp/issues/38)). DAQP
  checks none of its allocations. Without its copy of `f` it solved the
  problem with `f` taken as 0 and called that point optimal. zuqp now
  checks DAQP’s workspace after each setup, and raises an error of class
  `zuqp_alloc_error` when an array is missing, from
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md),
  [`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md),
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md),
  [`qp_update()`](https://pedrobtz.github.io/zuqp/reference/qp_update.md)
  and
  [`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md).
  A model’s own allocations raise the same class. A failure that DAQP’s
  setup writes through still crashes; that is reported upstream
  (darnstrom/daqp#317).

- zuqp is tested against the Maros–Mészáros set of convex QPs
  ([\#11](https://github.com/pedrobtz/zuqp/issues/11)). The test suite
  solves 27 small problems: the 26 of CUTE origin, whose SIF files are
  BSD-licensed, and QPTEST. CI solves the 72 dense problems. Every
  problem must reach the set’s published objective and pass a check of
  its KKT conditions. At DAQP v0.12.1, 71 of the 72 do on x86_64 Linux.
  DAQP calls QFORPLAN infeasible everywhere. It also calls QCAPRI
  infeasible on macOS arm64, where Apple clang’s FMA contraction changes
  its arithmetic ([\#18](https://github.com/pedrobtz/zuqp/issues/18)).
  Measured timings against quadprog, osqp and qpOASES are in the design;
  small one-shot solves are slower than `solve.QP()`, by the R wrapper’s
  overhead ([\#33](https://github.com/pedrobtz/zuqp/issues/33)).

- A small
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  is about six times faster
  ([\#33](https://github.com/pedrobtz/zuqp/issues/33)). At `n = 10` it
  took 113 µs and now takes 19 µs, and from `n = 20` it is faster than
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html).
  [`qp_settings()`](https://pedrobtz.github.io/zuqp/reference/qp_settings.md)
  with no argument returns its defaults checked once, when zuqp is
  built, and
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md),
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md)
  and
  [`qp_solve_quadprog()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_quadprog.md)
  take them without checking them again. Settings changed after
  [`qp_settings()`](https://pedrobtz.github.io/zuqp/reference/qp_settings.md)
  are still checked and converted on every call. Plain double inputs
  that need no conversion are checked by a fast path, their values in
  one pass in C. Any other input gets the full checks, with the same
  errors, warnings and conversions as before.

- The tests that use quadprog are skipped when it is not installed, as
  on a check without the suggested packages
  ([\#70](https://github.com/pedrobtz/zuqp/issues/70)). The enumeration
  oracle no longer reads any error of quadprog’s as an infeasible leaf,
  only its “constraints are inconsistent” one.

- Invalid input is an error of class `zuqp_invalid_argument`, and a
  setup DAQP refuses for a reason other than infeasibility one of class
  `zuqp_setup_error`; both inherit `zuqp_error`. Above 5,000 variables
  [`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
  warns with class `zuqp_large_problem`; past 46,339 it refuses, as
  DAQP’s sizes are `int`
  ([\#7](https://github.com/pedrobtz/zuqp/issues/7),
  [\#26](https://github.com/pedrobtz/zuqp/issues/26)).
