# qp_solve() on problems with a known solution (design section 14, D21):
# generate_qp(), the port of DAQP's Julia generator in helper-generate.R,
# builds each problem around its x, multipliers and active set. The
# tolerances scale with cond(H), as Stage 1 measured them in ctest/: at
# DAQP's default primal_tol a constraint within primal_tol of active may stay
# out of the working set, so the defaults are checked on x and the value; at
# primal_tol = 1e-12 the duals and the active set are checked too.

test_that("the known solution is found at cond(H) = 10", {
  expect_generated_solved(1e1)
})

test_that("the known solution is found at cond(H) = 1e3", {
  expect_generated_solved(1e3)
})

test_that("the known solution is found at cond(H) = 1e5", {
  expect_generated_solved(1e5)
})

test_that("generate_qp() builds what it says", {
  # The generator is an oracle, so it is checked on its own: its x and duals
  # satisfy the KKT conditions of its problem, its active set is where x is
  # on a side, and cond(H) is kappa.
  withr::local_seed(7)
  g <- generate_qp(n = 6, m = 9, ms = 4, n_active = 5, n_eq = 2, kappa = 1e3)
  k <- kkt_residuals(g, g$x, g$duals)
  expect_lt(k$stationarity, 1e-10)
  expect_lt(k$infeasibility, 1e-12)
  expect_lt(k$complementarity, 1e-10)
  expect_equal(kappa(g$H, exact = TRUE), 1e3, tolerance = 1e-8)
  lo <- c(g$lower, g$bl)
  up <- c(g$upper, g$bu)
  rows <- c(g$x, g$A %*% g$x)
  on_side <- abs(rows - lo) < 1e-9 | abs(rows - up) < 1e-9
  expect_identical(on_side, g$active)
  expect_identical(sum(g$active), 5L)
  expect_identical(sum(lo == up), 2L)
  # Free variables past ms have no bound and no multiplier.
  expect_identical(g$lower[5:6], c(-Inf, -Inf))
  expect_identical(g$duals[5:6], c(0, 0))
})
