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

test_that("quadprog_kkt() is zero at ?solve.QP's solution, worked out by hand", {
  # x = (10, 22, 44) / 21 with the second and third columns active:
  # D x - d = A[, 2:3] lambda gives lambda = (5, 44) / 21.
  qp <- quadprog_example()
  sol <- list(solution = c(10, 22, 44) / 21, Lagrangian = c(0, 5, 44) / 21)
  k <- quadprog_kkt(qp, sol)
  expect_lte(k$stationarity, 1e-15)
  expect_lte(k$infeasibility, 1e-15)
  expect_lte(k$complementarity, 1e-15)
  expect_identical(k$sign, 0)
  expect_identical(k$equality, 0)
})

test_that("quadprog_kkt() sees each condition broken", {
  qp <- quadprog_example()
  x <- c(10, 22, 44) / 21
  lam <- c(0, 5, 44) / 21
  # A multiplier off by 0.1 breaks stationarity.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = lam + c(0, 0.1, 0)))
  expect_gt(k$stationarity, 0.01)
  # x3 lowered by 1 breaks the third column, -2 x2 + x3 >= 0.
  k <- quadprog_kkt(qp, list(solution = x - c(0, 0, 1), Lagrangian = lam))
  expect_gt(k$infeasibility, 0.01)
  # A multiplier on a column with slack breaks complementarity.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(5, 5 / 21, 44 / 21)))
  expect_gt(k$complementarity, 0.01)
  # A negative inequality multiplier is seen.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(-0.5, 5, 44) / 21))
  expect_lt(k$sign, -0.01)
  # Equalities: the second column as one, its multiplier's size is checked,
  # either sign passing.
  qp$Amat <- qp$Amat[, c(2, 1, 3)]
  qp$bvec <- qp$bvec[c(2, 1, 3)]
  qp$meq <- 1
  for (s in c(1, -1)) {
    k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(s * 5, 0, 44) / 21))
    expect_lte(k$equality, 1e-15)
    expect_lte(k$stationarity, 1e-15)
  }
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(6, 0, 44) / 21))
  expect_gt(k$equality, 0.01)
  # An equality off its side is infeasible.
  k <- quadprog_kkt(
    qp,
    list(solution = x + c(0, 1, 0), Lagrangian = c(5, 0, 44) / 21)
  )
  expect_gt(k$infeasibility, 0.01)
})

test_that("make_infeasible() makes problems solve.QP() calls inconsistent", {
  skip_if_not_installed("quadprog")
  withr::local_seed(3)
  for (equality in c(FALSE, TRUE)) {
    qp <- random_quadprog(5, 4, n_eq = 1)
    expect_no_error(call_quadprog(quadprog::solve.QP, qp))
    bad <- make_infeasible(qp, equality = equality)
    expect_identical(ncol(bad$Amat), ncol(qp$Amat) + 2L)
    expect_equal(bad$meq, qp$meq + 2 * equality)
    expect_error(call_quadprog(quadprog::solve.QP, bad), "inconsistent")
  }
})

test_that("random_quadprog() is feasible at x0, with its equalities first", {
  withr::local_seed(4)
  qp <- random_quadprog(6, 5, n_eq = 2)
  slack <- as.vector(crossprod(qp$Amat, qp$x0)) - qp$bvec
  expect_identical(qp$meq, 2L)
  expect_lte(max(abs(slack[1:2])), 1e-12)
  expect_gte(min(slack[-(1:2)]), 0)
})

test_that("updated() replaces what an update gives and keeps the rest", {
  # A wrong updated() would hand the cold oracle the problem the model was
  # not given, which an update a model ignored would then match.
  p <- qp_problem(diag(2), c(1, 1), A = matrix(1, 1, 2), bl = 0, lower = 0)
  q <- updated(p, list(f = c(2, 3), bu = 4, upper = c(1, 1)))
  expect_identical(q$f, c(2, 3))
  expect_identical(q$bu, 4)
  expect_identical(q$upper, c(1, 1))
  expect_identical(q[c("H", "A", "bl", "lower")], p[c("H", "A", "bl", "lower")])
  expect_identical(updated(p, list()), p)
})

test_that("warm_cold_diff() is empty for equal solves and names each difference", {
  p <- qp_problem(diag(2), c(-1, -1), lower = c(0, 0), upper = c(0.5, 2))
  cold <- qp_solve(p$H, p$f, lower = p$lower, upper = p$upper)
  expect_identical(warm_cold_diff(p, cold, cold), character())
  off <- cold
  off$x <- cold$x + c(0, 1e-6)
  expect_match(warm_cold_diff(p, off, cold), "^x off", all = FALSE)
  off <- cold
  off$value <- cold$value + 1e-6
  expect_match(warm_cold_diff(p, off, cold), "^value off", all = FALSE)
  off <- cold
  off$duals <- cold$duals + c(1e-3, 0)
  d <- warm_cold_diff(p, off, cold)
  expect_match(d, "^duals off", all = FALSE)
  expect_match(d, "^KKT: stationarity", all = FALSE)
  off <- cold
  off$status <- "iteration_limit"
  off$success <- FALSE
  off$x <- c(NA_real_, NA_real_)
  d <- warm_cold_diff(p, off, cold)
  expect_match(d, "^status iteration_limit, cold optimal", all = FALSE)
  expect_match(d, "^success FALSE, cold TRUE", all = FALSE)
  expect_match(d, "^one has a point", all = FALSE)
  # The warm solution's own KKT residuals are checked, not only the
  # comparison: the same wrong point in both is still caught.
  bad <- cold
  bad$x <- c(0.5, 3)
  expect_match(warm_cold_diff(p, bad, bad), "^KKT", all = FALSE)
})

test_that("random_update() keeps x0 feasible, infinite sides infinite and equalities", {
  withr::local_seed(9)
  p <- random_convex_qp(6, 5, n_eq = 2)
  eq <- p$bl == p$bu
  for (kind in c("f", "bounds", "rows", "H", "A")) {
    q <- updated(p, random_update(p, kind))
    rows <- as.vector(q$A %*% q$x0)
    expect_true(all(q$lower <= q$x0 & q$x0 <= q$upper), label = kind)
    expect_true(all(q$bl - 1e-12 <= rows & rows <= q$bu + 1e-12), label = kind)
    expect_identical(q$bl == q$bu, eq, label = kind)
    expect_identical(is.infinite(q$lower), is.infinite(p$lower), label = kind)
    expect_identical(is.infinite(q$bu), is.infinite(p$bu), label = kind)
    expect_identical(isSymmetric(q$H), TRUE, label = kind)
    expect_gt(min(eigen(q$H, symmetric = TRUE, only.values = TRUE)$values), 0)
    changed <- vapply(names(p), function(x) !identical(p[[x]], q[[x]]), TRUE)
    expect_identical(
      sort(names(p)[changed]),
      sort(switch(
        kind,
        f = "f",
        bounds = c("lower", "upper"),
        rows = c("bl", "bu"),
        H = "H",
        A = c("A", "bl", "bu")
      )),
      label = kind
    )
  }
})
