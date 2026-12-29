# The edge cases of design section 14, each a permanent regression (roadmap
# Stage 6), against an analytic answer or quadprog::solve.QP(). Each test
# compares one list with one expectation, which keeps the file cheap under
# gctorture. Several of these cases are also covered, more widely, by the
# file of the stage that built the code; these are the short versions that
# name the edge.

test_that("crossed bounds are refused, and bounds a row cannot meet are infeasible", {
  # lower > upper is refused before C sees it (design section 6); bounds
  # that each hold but leave no point on the row x1 + x2 >= 3 (the box
  # [0, 1]^2 reaches 2 at most) are the infeasible status (D19), with x,
  # duals and active NA (D16).
  refused <- outcome_class(
    qp_solve(diag(2), c(1, 1), lower = c(1, 0), upper = c(0, 1))
  )
  res <- qp_solve(
    diag(2),
    c(-1, -1),
    A = matrix(1, 1, 2),
    bl = 3,
    lower = c(0, 0),
    upper = c(1, 1)
  )
  expect_identical(
    list(refused, res$status, res$success, res$x, res$duals, res$active),
    list(
      "zuqp_invalid_argument",
      "infeasible",
      FALSE,
      c(NA_real_, NA_real_),
      rep(NA_real_, 3),
      rep(NA, 3)
    )
  )
})

test_that("an unbounded LP is unbounded", {
  # min -x1 + x2 over x >= 0 decreases without bound along x1.
  res <- qp_solve(NULL, c(-1, 1), lower = c(0, 0))
  expect_identical(
    list(res$status, res$success, res$x),
    list("unbounded", FALSE, c(NA_real_, NA_real_))
  )
})

test_that("an LP with bounds only is solved at its vertex", {
  # min f'x over a box: each x_i at its lower bound when f_i > 0, at its
  # upper bound when f_i < 0; the duals are -f (H x + f + duals = 0), each
  # signed by its side (D16).
  f <- c(2, -3, 0.5)
  res <- qp_solve(NULL, f, lower = c(-1, -2, 0), upper = c(1, 4, 5))
  # x is on its bounds exactly (D20); the duals to rounding.
  expect_identical(
    list(res$status, res$x, res$value, res$active),
    list("optimal", c(-1, 4, 0), -14, rep(TRUE, 3))
  )
  expect_equal(res$duals, -f, tolerance = 1e-14)
})

test_that("a singular H is regularised and solved", {
  # min x1^2 - 2 x1 + x2 over [-5, 5] x [0, 3]: H = diag(2, 0) is singular.
  # x1 = 1 from the first term; x2 = 0 at its lower bound, with dual -1.
  res <- qp_solve(
    diag(c(2, 0)),
    c(-2, 1),
    lower = c(-5, 0),
    upper = c(5, 3)
  )
  expect_equal(
    list(res$status, res$regularised, res$x, res$value, res$duals),
    list("optimal", TRUE, c(1, 0), -1, c(0, -1)),
    tolerance = 1e-9
  )
})

test_that("a duplicated row gives the single row's solution", {
  skip_if_not_installed("quadprog")
  # min 1/2 |x|^2 - x1 - x2 s.t. x1 + x2 <= 1, twice. The solution and the
  # multiplier are the single row's, from solve.QP(): x = (0.5, 0.5), one
  # multiplier 0.5 shared between the copies.
  single <- quadprog::solve.QP(diag(2), c(1, 1), matrix(-1, 2, 1), -1)
  res <- qp_solve(
    diag(2),
    c(-1, -1),
    A = rbind(c(1, 1), c(1, 1)),
    bu = c(1, 1)
  )
  expect_equal(
    list(res$status, res$x, res$value, sum(res$duals[3:4]), res$duals[1:2]),
    list("optimal", single$solution, single$value, single$Lagrangian, c(0, 0)),
    tolerance = 1e-12
  )
})

test_that("duplicate equalities are solved when consistent and infeasible when not", {
  # x1 + x2 = 1 twice: x = (0.5, 0.5). x1 + x2 = 1 and x1 + x2 = 2: no
  # point meets both, and DAQP at v0.12.1 says infeasible, not a setup
  # error (D19).
  A <- rbind(c(1, 1), c(1, 1))
  same <- qp_solve(diag(2), c(-1, -1), A = A, bl = c(1, 1), bu = c(1, 1))
  apart <- qp_solve(diag(2), c(-1, -1), A = A, bl = c(1, 2), bu = c(1, 2))
  expect_equal(
    list(same$status, same$x, apart$status, apart$success, apart$x),
    list("optimal", c(0.5, 0.5), "infeasible", FALSE, c(NA_real_, NA_real_)),
    tolerance = 1e-14
  )
})

test_that("all-equality problems are their KKT systems", {
  # A square, nonsingular A pins x to solve(A, b); two equalities on three
  # variables leave the KKT system [H A'; A 0] [x; y] = [-f; b], solved by
  # base R, whose y is zuqp's row duals (H x + f + A'y = 0, D16).
  withr::local_seed(53)
  M <- matrix(stats::rnorm(9), 3)
  H <- crossprod(M) + diag(3)
  f <- stats::rnorm(3)
  A3 <- matrix(stats::rnorm(9), 3)
  b3 <- stats::rnorm(3)
  square <- qp_solve(H, f, A = A3, bl = b3, bu = b3)
  A2 <- A3[1:2, ]
  b2 <- b3[1:2]
  kkt <- solve(rbind(cbind(H, t(A2)), cbind(A2, matrix(0, 2, 2))), c(-f, b2))
  two <- qp_solve(H, f, A = A2, bl = b2, bu = b2)
  expect_equal(
    list(square$status, square$x, two$status, two$x, two$duals[4:5]),
    list("optimal", solve(A3, b3), "optimal", kkt[1:3], kkt[4:5]),
    tolerance = 1e-10
  )
})

test_that("a problem with one variable is its clamped minimiser", {
  skip_if_not_installed("quadprog")
  # min x^2 + 3 x: -1.5 unconstrained; on [-1, 1], -1 at the lower bound
  # with dual -(2 * -1 + 3) = -1; and solve.QP() agrees on both.
  free <- qp_solve(matrix(2), 3)
  boxed <- qp_solve(matrix(2), 3, lower = -1, upper = 1)
  qp <- quadprog::solve.QP(matrix(2), -3, matrix(c(1, -1), 1), c(-1, -1))
  expect_equal(
    list(free$x, free$value, boxed$x, boxed$value, boxed$duals, boxed$active),
    list(-1.5, -2.25, qp$solution, qp$value, -1, TRUE),
    tolerance = 1e-14
  )
})

test_that("infinite bounds and sides constrain nothing", {
  # Every bound at -Inf and Inf, and a row with sides -Inf and Inf: the
  # unconstrained minimiser solve(H, -f), with no active constraint.
  withr::local_seed(59)
  M <- matrix(stats::rnorm(16), 4)
  H <- crossprod(M) + diag(4)
  f <- stats::rnorm(4)
  res <- qp_solve(
    H,
    f,
    A = matrix(stats::rnorm(4), 1),
    bl = -Inf,
    bu = Inf,
    lower = rep(-Inf, 4),
    upper = rep(Inf, 4)
  )
  expect_equal(
    list(res$status, res$x, res$duals, res$active),
    list("optimal", solve(H, -f), rep(0, 5), rep(FALSE, 5)),
    tolerance = 1e-10
  )
})

test_that("a bound on one side only binds on that side", {
  skip_if_not_installed("quadprog")
  # min 1/2 (x1^2 + 2 x2^2) + x1 - 4 x2: unconstrained (-1, 2). A lower
  # bound only, x1 >= 0, gives (0, 2); an upper bound only, x2 <= 1, gives
  # (-1, 1); solve.QP() on the same problems.
  H <- diag(c(1, 2))
  f <- c(1, -4)
  low <- qp_solve(H, f, lower = c(0, -Inf))
  up <- qp_solve(H, f, upper = c(Inf, 1))
  qp_low <- quadprog::solve.QP(H, -f, matrix(c(1, 0), 2), 0)
  qp_up <- quadprog::solve.QP(H, -f, matrix(c(0, -1), 2), -1)
  expect_equal(
    list(low$x, low$active, up$x, up$active),
    list(qp_low$solution, c(TRUE, FALSE), qp_up$solution, c(FALSE, TRUE)),
    tolerance = 1e-14
  )
})

test_that("a small knapsack reaches its optimum", {
  # Weights 5, 4, 3, values 10, 7, 5, capacity 7: the best subset is items
  # 2 and 3, worth 12, as weighing every subset shows, where the relaxation
  # takes item 1 and half of item 2 (13.5), so the binaries are what finds
  # it. (The ten-item P01 knapsack is in test-binary.R.)
  w <- c(5, 4, 3)
  v <- c(10, 7, 5)
  subsets <- as.matrix(expand.grid(rep(list(0:1), 3)))
  worth <- as.vector(subsets %*% v)
  worth[as.vector(subsets %*% w) > 7] <- -Inf
  res <- qp_solve(NULL, -v, A = matrix(w, 1), bu = 7, binary = 1:3)
  expect_identical(
    list(max(worth), res$success, res$x, res$value),
    list(12, TRUE, c(0, 1, 1), -12)
  )
})

test_that("binaries with a singular H and with H = NULL reach the enumerated optimum", {
  # Enumeration of the binaries (helper-binary.R) is the oracle: each leaf
  # solved by qp_solve() with its KKT residuals checked for a singular H
  # (value to 1e-6, as x is not unique), and by vertex enumeration for the
  # LP.
  withr::local_seed(61)
  singular <- random_miqp(n = 4, nb = 2, r = 2, rank = 2)
  ora_s <- enumerate_binaries(singular, singular$binary, leaf = kkt_leaf)
  res_s <- solve_binary(singular)
  lp <- random_miqp(n = 4, nb = 2, r = 2)
  lp$H <- NULL
  ora_l <- enumerate_binaries(lp, lp$binary, leaf = lp_leaf)
  res_l <- solve_binary(lp)
  d <- c(
    binary_diff(
      res_s,
      ora_s,
      singular$lower,
      singular$upper,
      singular$binary,
      tol = 1e-6,
      x_tol = Inf
    ),
    binary_diff(res_l, ora_l, lp$lower, lp$upper, lp$binary)
  )
  expect_identical(d, character())
})
