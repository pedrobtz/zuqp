# Exit flags to statuses and success (design section 5, D18, D19), and
# regularised (D19). The oracle for the mapping is the design's table, and
# for the flags DAQP's constants.h at the pin; the flags DAQP can be made to
# return are reached by real solves, the rest through a made-up outcome
# (made_up_result(), src/zqp_result.c).

test_that("every exit flag maps to its status, and any other to unknown", {
  statuses <- design_statuses()
  p <- box_problem()
  for (i in seq_len(nrow(statuses))) {
    res <- made_up_result(p, statuses$code[[i]], x = c(0.5, 1))
    expect_identical(res$status, statuses$status[[i]])
    expect_identical(res$code, statuses$code[[i]])
  }
  # A flag a re-vendor might add degrades to "unknown", with its code, and
  # is never an error.
  for (code in c(0L, 6L, 99L, -9L, -100L)) {
    res <- made_up_result(p, code, x = c(0.5, 1))
    expect_identical(res$status, "unknown")
    expect_identical(res$code, code)
    expect_false(res$success)
    # A positive flag has a point, as every positive flag DAQP has does.
    expect_identical(anyNA(res$x), code <= 0)
    expect_identical(anyNA(res$duals), TRUE)
  }
})

test_that("success is TRUE for optimal and soft_optimal only, without binaries", {
  statuses <- design_statuses()
  # D18: optimal_inexact counts only with binary constraints, which arrive in
  # Stage 5; constrained_point and feasible never count.
  p <- box_problem()
  for (i in seq_len(nrow(statuses))) {
    code <- statuses$code[[i]]
    res <- made_up_result(p, code, x = c(0.5, 1))
    expect_identical(
      res$success,
      code %in% c(1L, 2L),
      label = statuses$status[[i]]
    )
    # A point for a positive flag, none for a negative one.
    expect_identical(anyNA(res$x), code < 0, label = statuses$status[[i]])
    expect_identical(anyNA(res$duals), !(code %in% c(1L, 2L)))
    expect_identical(anyNA(res$active), !(code %in% c(1L, 2L)))
  }
})

test_that("each exit flag in constants.h has the design's status", {
  statuses <- design_statuses()
  # The vendored header is the other side: a flag a re-vendor adds or
  # renumbers fails here before it reaches a user as "unknown".
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  lines <- readLines(
    file.path(dir, "src", "vendor", "daqp", "include", "constants.h")
  )
  defs <- regmatches(
    lines,
    regexec("^#define DAQP_EXIT_([A-Z_]+) +(-?[0-9]+)", lines)
  )
  defs <- defs[lengths(defs) == 3]
  macros <- vapply(defs, `[[`, "", 2)
  codes <- as.integer(vapply(defs, `[[`, "", 3))
  expect_setequal(macros, statuses$macro)
  expect_identical(codes, statuses$code[match(macros, statuses$macro)])
  p <- box_problem()
  for (k in seq_along(codes)) {
    res <- made_up_result(p, codes[[k]], x = c(0.5, 1))
    expect_identical(
      res$status,
      statuses$status[statuses$macro == macros[[k]]]
    )
  }
})

test_that("an optimal solve is optimal and a success", {
  res <- solve_checked(box_problem())
  expect_identical(res$status, "optimal")
  expect_identical(res$code, 1L)
  expect_true(res$success)
  expect_identical(res$x, c(0.5, 1))
})

test_that("0 x = 1 is infeasible from DAQP's setup, a status and not an error", {
  # A zero row with equal sides of 1: DAQP's setup returns -1 (D19).
  p <- qp_problem(diag(2), c(1, 1), A = matrix(0, 1, 2), bl = 1, bu = 1)
  res <- solve_raw(p)
  expect_identical(attr(res, "daqp")$setup_flag, -1L)
  expect_identical(res$status, "infeasible")
  expect_identical(res$code, -1L)
  expect_false(res$success)
  expect_identical(res$iterations, 0L)
  expect_identical(res$x, c(NA_real_, NA_real_))
})

test_that("inconsistent duplicate equalities are infeasible from setup", {
  # x1 + x2 = 1 and x1 + x2 = 2 (D19: v0.12.1 reports -1, not -6).
  p <- qp_problem(
    diag(2),
    c(1, 1),
    A = rbind(c(1, 1), c(1, 1)),
    bl = c(1, 2),
    bu = c(1, 2)
  )
  res <- solve_raw(p)
  expect_identical(attr(res, "daqp")$setup_flag, -1L)
  expect_identical(res$status, "infeasible")
  expect_false(res$success)
  # Consistent duplicates are no problem: one carries the multiplier.
  p$bl <- p$bu <- c(1, 1)
  res <- solve_checked(p)
  expect_identical(res$status, "optimal")
  expect_equal(res$x, c(0.5, 0.5), tolerance = 1e-14)
})

test_that("an infeasibility the solve finds is infeasible too", {
  # x1 + x2 >= 3 with both in [0, 1]: setup succeeds, the solve says -1.
  p <- qp_problem(
    diag(2),
    c(1, 1),
    A = matrix(1, 1, 2),
    bl = 3,
    lower = 0,
    upper = 1
  )
  res <- solve_raw(p)
  expect_identical(attr(res, "daqp")$setup_flag, 1L)
  expect_identical(res$status, "infeasible")
  expect_identical(res$code, -1L)
  expect_false(res$success)
  expect_gt(res$iterations, 0L)
})

test_that("iter_limit stops a solve with iteration_limit", {
  res <- qp_solve(
    diag(30),
    rep(1, 30),
    lower = 0,
    settings = qp_settings(iter_limit = 3)
  )
  expect_identical(res$status, "iteration_limit")
  expect_identical(res$code, -4L)
  expect_false(res$success)
  expect_identical(res$iterations, 3L)
})

test_that("time_limit stops a solve with time_limit", {
  # Fifty bounds become active one by one; DAQP checks its timer every 32
  # iterations, and 1e-9 s has passed by the first check.
  res <- qp_solve(
    diag(50),
    rep(1, 50),
    lower = 0,
    settings = qp_settings(time_limit = 1e-9)
  )
  expect_identical(res$status, "time_limit")
  expect_identical(res$code, -7L)
  expect_false(res$success)
  expect_gt(res$solve_time, 0)
  expect_identical(res$iterations, 32L)
  # With no limit (0, the default, or Inf) the same problem is solved.
  for (limit in c(0, Inf)) {
    res <- qp_solve(
      diag(50),
      rep(1, 50),
      lower = 0,
      settings = qp_settings(time_limit = limit)
    )
    expect_identical(res$status, "optimal")
  }
})

test_that("a setup DAQP refuses for a reason other than infeasibility is a zuqp_setup_error", {
  # A singular H with regularisation turned off (eps_prox = 0): DAQP's
  # factorisation in setup returns NONCONVEX (design section 10).
  H <- diag(c(1, 0, 1))
  expect_error(
    qp_solve(
      H,
      c(1, 1, 1),
      lower = -1,
      upper = 1,
      settings = qp_settings(eps_prox = 0)
    ),
    class = "zuqp_setup_error"
  )
  cnd <- tryCatch(
    qp_solve(
      H,
      c(1, 1, 1),
      lower = -1,
      upper = 1,
      settings = qp_settings(eps_prox = 0)
    ),
    error = identity
  )
  expect_identical(
    class(cnd),
    c("zuqp_setup_error", "zuqp_error", "error", "condition")
  )
  expect_match(conditionMessage(cnd), "nonconvex", fixed = TRUE)
  expect_match(conditionMessage(cnd), "-5", fixed = TRUE)
  # Regularised, the default, the same problem solves.
  expect_identical(
    qp_solve(H, c(1, 1, 1), lower = -1, upper = 1)$status,
    "optimal"
  )
})

test_that("regularised is TRUE on a singular H whose equalities are eliminated", {
  # H of rank 4 in 12 variables, six equalities: DAQP eliminates them (n >=
  # 12, more than 5, H not diagonal), and the reduced Hessian W'HW is still
  # singular, so the eliminated problem takes proximal-point iterations.
  # The original problem's own n_prox stays 0 (D19), so regularised must be
  # read from the eliminated one.
  withr::local_seed(1)
  n <- 12
  H <- crossprod(matrix(stats::rnorm(4 * n), 4))
  A <- matrix(stats::rnorm(6 * n), 6)
  b <- as.vector(A %*% stats::rnorm(n))
  p <- qp_problem(
    H,
    stats::rnorm(n),
    A = A,
    bl = b,
    bu = b,
    lower = -10,
    upper = 10
  )
  res <- solve_raw(p)
  expect_identical(res$status, "optimal")
  expect_true(attr(res, "daqp")$reduced)
  expect_gt(attr(res, "daqp")$n_prox, 0L)
  expect_true(res$regularised)
  expect_kkt(p, res, tol = 1e-6)
  # Without elimination the same problem is regularised as a whole.
  res <- solve_raw(p, qp_settings(eq_reduction = -1))
  expect_false(attr(res, "daqp")$reduced)
  expect_true(res$regularised)
  # A positive definite H with the same equalities is not.
  p$H <- diag(n) + 0.5
  res <- solve_raw(p)
  expect_true(attr(res, "daqp")$reduced)
  expect_false(res$regularised)
})

test_that("regularised is FALSE when setup fails, and from n_prox otherwise", {
  p <- box_problem()
  expect_false(made_up_result(p, 1, c(0.5, 1), n_prox = 0L)$regularised)
  expect_true(made_up_result(p, 1, c(0.5, 1), n_prox = 2L)$regularised)
  res <- qp_solve(diag(2), c(1, 1), A = matrix(0, 1, 2), bl = 1, bu = 1)
  expect_false(res$regularised)
})
