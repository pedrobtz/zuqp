# duals and active (D16) and the snap (D20). The oracles are KKT points
# worked out by hand, the stationarity identity of design section 5, and
# for the eliminated equalities the KKT system solved by base R.

test_that("each kind of active constraint has the dual its side gives", {
  # min 1/2 ||x||^2 with, active at the solution:
  # x1 >= 1 (lower bound): x1 = 1, dual -1;
  # x2 <= -1 (upper bound): x2 = -1, dual +1;
  # x3 + x4 >= 2 (row, lower side): x3 = x4 = 1, dual -1;
  # x5 <= -3 (row, upper side): x5 = -3, dual +3.
  p <- qp_problem(
    H = diag(5),
    f = rep(0, 5),
    A = rbind(c(0, 0, 1, 1, 0), c(0, 0, 0, 0, 1)),
    bl = c(2, -Inf),
    bu = c(Inf, -3),
    lower = c(1, -Inf, -Inf, -Inf, -Inf),
    upper = c(Inf, -1, Inf, Inf, Inf)
  )
  res <- solve_checked(p)
  expect_identical(res$status, "optimal")
  expect_equal(res$x, c(1, -1, 1, 1, -3), tolerance = 1e-12)
  expect_equal(res$duals, c(-1, 1, 0, 0, 0, -1, 3), tolerance = 1e-12)
  expect_identical(res$active, c(TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, TRUE))
  expect_lt(max(abs(stationarity(p, res))), 1e-12)
})

test_that("an equality has the dual of either sign its solution needs", {
  # min 1/2 ||x||^2 s.t. x1 + x2 = 2: x = (1, 1), dual -1; and = -2:
  # x = (-1, -1), dual +1.
  for (b in c(2, -2)) {
    p <- qp_problem(diag(2), c(0, 0), A = matrix(1, 1, 2), bl = b, bu = b)
    res <- solve_raw(p)
    expect_kkt(p, res)
    expect_false(attr(res, "daqp")$reduced)
    expect_equal(res$x, rep(b / 2, 2), tolerance = 1e-12)
    expect_equal(res$duals, c(0, 0, -b / 2), tolerance = 1e-12)
    expect_identical(res$active, c(FALSE, FALSE, TRUE))
  }
})

test_that("eliminated equalities have the duals of the KKT system", {
  # Twelve variables and six equalities, enough for DAQP's automatic
  # elimination (n >= 12, more than 5 equalities, a non-diagonal H). With
  # only equalities the solution is that of the linear KKT system
  # [H A'; A 0] (x, lam) = (-f, b), solved here by base R.
  withr::local_seed(11)
  n <- 12
  H <- diag(n) + 0.5
  f <- stats::rnorm(n)
  A <- matrix(stats::rnorm(6 * n), 6)
  b <- as.vector(A %*% stats::rnorm(n))
  kkt <- solve(rbind(cbind(H, t(A)), cbind(A, matrix(0, 6, 6))), c(-f, b))
  p <- qp_problem(H, f, A = A, bl = b, bu = b)
  res <- solve_raw(p)
  expect_kkt(p, res)
  expect_true(attr(res, "daqp")$reduced)
  expect_equal(res$x, kkt[1:n], tolerance = 1e-10)
  expect_equal(res$duals, c(rep(0, n), kkt[n + 1:6]), tolerance = 1e-10)
  expect_identical(res$active, rep(c(FALSE, TRUE), c(n, 6)))
  expect_lt(max(abs(stationarity(p, res))), 1e-10)
})

test_that("forcing elimination with eq_reduction = 1 keeps the same duals", {
  # The same identity on a problem too small for the automatic policy: the
  # equality x1 + x2 + x3 = 3 with x3 <= 0.5 active; by hand x = (1.25,
  # 1.25, 0.5), the row's dual -1.25 and the bound's 0.75.
  p <- qp_problem(
    diag(3),
    c(0, 0, 0),
    A = matrix(1, 1, 3),
    bl = 3,
    bu = 3,
    upper = c(Inf, Inf, 0.5)
  )
  for (policy in c(-1, 1)) {
    res <- solve_raw(p, qp_settings(eq_reduction = policy))
    expect_kkt(p, res)
    expect_identical(attr(res, "daqp")$reduced, policy == 1)
    expect_equal(res$x, c(1.25, 1.25, 0.5), tolerance = 1e-12)
    expect_equal(res$duals, c(0, 0, 0.75, -1.25), tolerance = 1e-12)
    expect_identical(res$active, c(FALSE, FALSE, TRUE, TRUE))
  }
})

test_that("an equality the unconstrained solution meets is active with dual 0", {
  # min 1/2 ||x||^2 - x1 - x2 has its minimum at (1, 1), which meets
  # x1 + x2 = 2 already: DAQP keeps the equality in its working set with a
  # multiplier of 0 (D16).
  p <- qp_problem(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = 2, bu = 2)
  res <- solve_checked(p)
  expect_equal(res$x, c(1, 1), tolerance = 1e-14)
  expect_identical(res$active, c(FALSE, FALSE, TRUE))
  expect_lt(max(abs(res$duals)), 1e-14)
})

test_that("duals and active are NA when success is FALSE", {
  # Infeasible: x1 + x2 >= 3 with both at most 1.
  infeasible <- qp_solve(
    diag(2),
    c(1, 1),
    A = matrix(1, 1, 2),
    bl = 3,
    lower = 0,
    upper = 1
  )
  # Stopped by the iteration limit on its way to 20 active bounds.
  stopped <- qp_solve(
    diag(20),
    rep(1, 20),
    lower = 0,
    settings = qp_settings(iter_limit = 5)
  )
  for (res in list(infeasible, stopped)) {
    expect_false(res$success)
    expect_identical(res$duals, rep(NA_real_, length(res$duals)))
    expect_identical(res$active, rep(NA, length(res$active)))
    expect_identical(res$x, rep(NA_real_, length(res$x)))
    expect_identical(res$value, NA_real_)
  }
  expect_length(infeasible$duals, 3L)
  expect_length(stopped$duals, 20L)
})

test_that("x is exactly on every bound in the final working set, within primal_tol of DAQP's", {
  # Generated problems with every variable bounded and many bounds active:
  # DAQP forms x from the dual, so it misses most active bounds by rounding
  # (D20). The side is read from DAQP's x, not from the result.
  withr::local_seed(42)
  missed <- 0
  snapped <- 0
  for (i in 1:40) {
    n <- sample(4:15, 1)
    g <- generate_qp(n, m = n + 3, ms = n, n_active = n - 1, kappa = 1e3)
    res <- solve_raw(g)
    expect_kkt(g, res)
    daqp_x <- attr(res, "daqp")$x
    bounds <- which(res$active[seq_len(n)])
    near <- ifelse(
      abs(daqp_x - g$lower) <= abs(daqp_x - g$upper),
      g$lower,
      g$upper
    )
    expect_identical(res$x[bounds], near[bounds])
    expect_lte(max(abs(res$x - daqp_x)), qp_settings()$primal_tol)
    # Off the working set, x is DAQP's own.
    expect_identical(res$x[-bounds], daqp_x[-bounds])
    missed <- missed + sum(daqp_x[bounds] != near[bounds])
    snapped <- snapped + length(bounds)
  }
  # The snap changes something: DAQP alone was off on some active bound.
  expect_gt(missed, 0)
  expect_gt(snapped, 100)
})

test_that("the snap uses the side DAQP's working set names, and only a finite one", {
  # Made-up outcomes through the result code: x1 active at its lower bound,
  # x2 at its upper one, x3 marked active on an infinite side, x4 inactive.
  p <- qp_problem(
    diag(4),
    rep(0, 4),
    lower = c(0.1, -1, -Inf, -1),
    upper = c(1, 2, 5, 1)
  )
  x <- c(0.1 + 1e-13, 2 - 3e-13, 7, 0.5 + 1e-13)
  active <- c(TRUE, TRUE, TRUE, FALSE)
  lower <- c(TRUE, FALSE, TRUE, FALSE)
  res <- made_up_result(p, 1, x, active = active, lower = lower)
  expect_identical(res$x, c(0.1, 2, 7, 0.5 + 1e-13))
  expect_identical(attr(res, "daqp")$x, x)
  # The value is the objective at the snapped x.
  expect_equal(res$value, 0.5 * sum(res$x^2), tolerance = 1e-15)
  # No point, no snap: x is NA for a negative flag.
  res <- made_up_result(p, -4, x, active = active, lower = lower)
  expect_identical(res$x, rep(NA_real_, 4))
})
