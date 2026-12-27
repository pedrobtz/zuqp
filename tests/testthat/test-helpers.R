# The helpers other tests trust: a kkt_residuals() that returned zeros would
# turn every KKT check into a pass, so it is checked on points whose
# residuals are known.

test_that("kkt_residuals() is zero at a KKT point worked out by hand", {
  # min 1/2 |x|^2 - 2 x1 - 2 x2 s.t. x1 + x2 <= 1, x1 >= 0.75: x = (0.75,
  # 0.25), the row's dual 1.75 and the bound's -0.5 (H x + f + duals[1:2] +
  # t(A) duals[3] = (0.75 - 2 - 0.5 + 1.75, 0.25 - 2 + 1.75) = 0).
  p <- qp_problem(
    diag(2),
    c(-2, -2),
    A = matrix(1, 1, 2),
    bu = 1,
    lower = c(0.75, -Inf)
  )
  k <- kkt_residuals(p, c(0.75, 0.25), c(-0.5, 0, 1.75))
  expect_identical(
    k,
    list(stationarity = 0, infeasibility = 0, complementarity = 0)
  )
})

test_that("kkt_residuals() sees each condition broken", {
  p <- qp_problem(
    diag(2),
    c(-2, -2),
    A = matrix(1, 1, 2),
    bu = 1,
    lower = c(0.75, -Inf)
  )
  x <- c(0.75, 0.25)
  duals <- c(-0.5, 0, 1.75)
  # A dual of the wrong sign breaks stationarity.
  k <- kkt_residuals(p, x, c(0.5, 0, 1.75))
  expect_gt(k$stationarity, 0.1)
  # A point below its bound is infeasible: x1 = 0.5 < 0.75, by 0.25 over the
  # scale 1.
  k <- kkt_residuals(p, c(0.5, 0.25), duals)
  expect_equal(k$infeasibility, 0.25)
  # A dual on a constraint the point is not on breaks complementarity.
  k <- kkt_residuals(p, c(0.75, 0), c(-0.5, 0, 1.75))
  expect_gt(k$complementarity, 0.1)
  # And on a side that is infinite, it is Inf.
  k <- kkt_residuals(p, x, c(-0.5, -0.1, 1.75))
  expect_identical(k$complementarity, Inf)
  # expect_kkt() compares the same residuals with its tolerances.
  res <- list(x = x, duals = duals, success = TRUE)
  expect_identical(expect_kkt(p, res), kkt_residuals(p, x, duals))
})

test_that("stationarity() is H x + f + the duals' terms", {
  p <- qp_problem(diag(2), c(-2, -2), A = matrix(1, 1, 2))
  res <- list(x = c(1, 2), duals = c(0.5, -1, 3))
  expect_identical(stationarity(p, res), c(1 - 2 + 0.5 + 3, 2 - 2 - 1 + 3))
  p$A <- NULL
  res$duals <- c(0.5, -1)
  expect_identical(stationarity(p, res), c(-0.5, -1))
})
