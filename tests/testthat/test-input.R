# Inputs and names (design section 6, D22): inputs the design calls
# equivalent give identical results (the differential oracle), the result
# of the base double input; and the shared fields of section 5.

test_that("integer input is double input", {
  H <- matrix(c(4L, 1L, 0L, 1L, 3L, 1L, 0L, 1L, 2L), 3)
  A <- matrix(c(1L, 2L, 1L, 0L, 1L, -1L), 2)
  f <- c(-3L, 2L, -1L)
  base <- qp_solve(
    H + 0,
    f + 0,
    A = A + 0,
    bl = c(-1, -2),
    bu = c(1, 2),
    lower = c(-1, -1, -1),
    upper = c(1, 1, 1)
  )
  ints <- qp_solve(
    H,
    f,
    A = A,
    bl = c(-1L, -2L),
    bu = c(1L, 2L),
    lower = -1L,
    upper = 1L
  )
  expect_identical(untimed(ints), untimed(base))
  expect_identical(base$status, "optimal")
})

test_that("Matrix input is base matrix input", {
  skip_if_not_installed("Matrix")
  withr::local_seed(42)
  n <- 6
  p <- random_convex_qp(n, 4)
  base <- untimed(solve_checked(p))
  expect_identical(base$status, "optimal")
  Hs <- list(
    dsyMatrix = Matrix::Matrix(p$H),
    dsCMatrix = Matrix::Matrix(p$H, sparse = TRUE),
    dgeMatrix = methods::as(Matrix::Matrix(p$H), "generalMatrix"),
    dgCMatrix = methods::as(
      Matrix::Matrix(p$H, sparse = TRUE),
      "generalMatrix"
    )
  )
  As <- list(
    dgeMatrix = Matrix::Matrix(p$A),
    dgCMatrix = Matrix::Matrix(p$A, sparse = TRUE)
  )
  for (what in names(Hs)) {
    expect_identical(class(Hs[[what]])[[1]], what)
    q <- p
    q$H <- Hs[[what]]
    expect_identical(untimed(solve_checked(q)), base, label = what)
  }
  for (what in names(As)) {
    expect_identical(class(As[[what]])[[1]], what)
    q <- p
    q$A <- As[[what]]
    expect_identical(untimed(solve_checked(q)), base, label = what)
  }
  # A diagonal Matrix, ddiMatrix.
  q <- p
  q$H <- Matrix::Diagonal(n, 2)
  q2 <- p
  q2$H <- diag(2, n)
  expect_identical(untimed(solve_checked(q)), untimed(solve_checked(q2)))
})

test_that("nearPD()'s result is taken, as solve.QP() takes it", {
  skip_if_not_installed("Matrix")
  # An indefinite matrix, made positive definite by nearPD(), whose result
  # is a dpoMatrix in a list.
  M <- matrix(c(2, 1.9, 0, 1.9, 1, 0.5, 0, 0.5, 1), 3)
  pd <- Matrix::nearPD(M)$mat
  expect_s4_class(pd, "dpoMatrix")
  f <- c(-1, 0, 1)
  res <- qp_solve(pd, f, lower = -2, upper = 2)
  base <- qp_solve(as.matrix(pd), f, lower = -2, upper = 2)
  expect_identical(untimed(res), untimed(base))
  # quadprog agrees with it, from the same matrix.
  skip_if_not_installed("quadprog")
  qp <- quadprog::solve.QP(
    pd,
    -f,
    cbind(diag(3), -diag(3)),
    c(rep(-2, 3), rep(-2, 3))
  )
  expect_equal(res$x, qp$solution, tolerance = 1e-8)
})

test_that("logical matrices are refused, base or Matrix", {
  expect_error(
    qp_solve(diag(2) > 0, c(1, 1)),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(diag(2), c(1, 1), A = matrix(TRUE, 1, 2), bl = 0),
    class = "zuqp_invalid_argument"
  )
  skip_if_not_installed("Matrix")
  M <- Matrix::Matrix(matrix(c(1, 1, 2, 0), 2), sparse = TRUE)
  logical_matrices <- list(
    ldiMatrix = Matrix::Diagonal(2) > 0,
    lgCMatrix = M != 0,
    ngCMatrix = methods::as(M, "nMatrix")
  )
  for (what in names(logical_matrices)) {
    expect_identical(class(logical_matrices[[what]])[[1]], what)
    expect_error(
      qp_solve(logical_matrices[[what]], c(1, 1)),
      class = "zuqp_invalid_argument",
      label = what
    )
    expect_error(
      qp_solve(diag(2), c(1, 1), A = logical_matrices[[what]], bl = 0),
      class = "zuqp_invalid_argument",
      label = what
    )
  }
})

test_that("A = NULL and an A with no rows are the same problem", {
  p <- valid_args()
  none <- untimed(qp_solve(p$H, p$f, lower = p$lower, upper = p$upper))
  zero_rows <- untimed(
    qp_solve(p$H, p$f, A = matrix(0, 0, 2), lower = p$lower, upper = p$upper)
  )
  expect_identical(zero_rows, none)
  expect_length(none$duals, 2)
  expect_length(none$active, 2)
  skip_if_not_installed("Matrix")
  sparse_none <- untimed(qp_solve(
    p$H,
    p$f,
    A = Matrix::Matrix(0, 0, 2, sparse = TRUE),
    lower = p$lower,
    upper = p$upper
  ))
  expect_identical(sparse_none, none)
})

test_that("a side of length 1 is recycled", {
  p <- valid_args()
  A <- rbind(c(1, 1), c(1, -1))
  full <- untimed(qp_solve(
    p$H,
    p$f,
    A = A,
    bl = c(-0.5, -0.5),
    bu = c(0.5, 0.5),
    lower = c(-2, -2),
    upper = c(2, 2)
  ))
  short <- untimed(qp_solve(
    p$H,
    p$f,
    A = A,
    bl = -0.5,
    bu = 0.5,
    lower = -2,
    upper = 2
  ))
  expect_identical(short, full)
  expect_identical(full$x, c(0.25, 0.25))
})

test_that("f = NULL is f = 0", {
  p <- valid_args()
  expect_identical(
    untimed(qp_solve(p$H, NULL, lower = c(1, -1), upper = 2)),
    untimed(qp_solve(p$H, c(0, 0), lower = c(1, -1), upper = 2))
  )
})

test_that("a matrix with one row or column is the vector of its entries", {
  p <- valid_args()
  A <- rbind(c(1, 1), c(1, -1))
  x0 <- c(0.5, 0.25)
  # bl from A %*% x0 is a one-column matrix.
  vec <- untimed(qp_solve(p$H, p$f, A = A, bl = as.vector(A %*% x0)))
  expect_identical(
    untimed(qp_solve(p$H, p$f, A = A, bl = A %*% x0)),
    vec
  )
  expect_identical(
    untimed(qp_solve(p$H, p$f, A = A, bl = t(A %*% x0))),
    vec
  )
  # f as a one-row matrix and as a one-dimensional array.
  vec <- untimed(qp_solve(p$H, c(-1, 2), lower = 0))
  expect_identical(untimed(qp_solve(p$H, matrix(c(-1, 2), 1), lower = 0)), vec)
  expect_identical(untimed(qp_solve(p$H, array(c(-1, 2)), lower = 0)), vec)
})

test_that("classed vectors are refused, not read as their codes", {
  p <- valid_args()
  expect_error(
    qp_solve(p$H, factor(c(3, 7))),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(p$H, p$f, lower = as.Date(c(0, 0))),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(p$H, p$f, upper = structure(c(1, 1), class = "integer64")),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(p$H, p$f, upper = as.difftime(c(1, 1), units = "secs")),
    class = "zuqp_invalid_argument"
  )
})

test_that("x is named from colnames(H), else names(f), else not", {
  H <- diag(2)
  dimnames(H) <- list(c("r1", "r2"), c("a", "b"))
  f <- c(u = -1, v = -1)
  expect_named(qp_solve(H, f)$x, c("a", "b"))
  expect_named(qp_solve(unname(H), f)$x, c("u", "v"))
  expect_null(names(qp_solve(unname(H), unname(f))$x))
  # Only x is named; the duals and active are bounds then rows.
  res <- qp_solve(H, f, A = matrix(1, 1, 2), bl = 0, lower = 0)
  expect_null(names(res$duals))
  expect_null(names(res$active))
  # A linear program takes names(f).
  expect_named(qp_solve(NULL, f, lower = 0, upper = 1)$x, c("u", "v"))
  # Names are kept as given: repeated, non-ASCII, empty.
  H2 <- diag(3)
  colnames(H2) <- c("w", "w", "\u00e9t\u00e9")
  expect_identical(names(qp_solve(H2, c(1, 1, 1))$x), colnames(H2))
  f3 <- c(1, 1, 1)
  names(f3) <- c("a", "", "c")
  expect_identical(names(qp_solve(diag(3), f3)$x), c("a", "", "c"))
  # A Matrix's colnames name x too.
  skip_if_not_installed("Matrix")
  expect_named(qp_solve(Matrix::Matrix(H), f)$x, c("a", "b"))
})

test_that("x, value, status and success have the shared types, whatever the status", {
  # Design section 5 (D22): x double of length n, NA without a solution;
  # value double of length 1; status a string and success a logical,
  # neither NA.
  results <- list(
    optimal = qp_solve(diag(3), c(1, 1, 1), lower = 0),
    infeasible_setup = qp_solve(
      diag(3),
      c(1, 1, 1),
      A = matrix(0, 1, 3),
      bl = 1,
      bu = 1
    ),
    infeasible = qp_solve(
      diag(3),
      c(1, 1, 1),
      A = matrix(1, 1, 3),
      bl = 4,
      upper = 1
    ),
    unbounded = qp_solve(NULL, c(-1, 1, 1), lower = 0),
    iteration_limit = qp_solve(
      diag(3),
      c(1, 1, 1),
      lower = 0,
      settings = qp_settings(iter_limit = 1)
    )
  )
  for (what in names(results)) {
    res <- results[[what]]
    expect_s3_class(res, "zuqp_result")
    expect_type(res$x, "double")
    expect_length(res$x, 3)
    expect_type(res$value, "double")
    expect_length(res$value, 1)
    expect_type(res$status, "character")
    expect_length(res$status, 1)
    expect_false(is.na(res$status))
    expect_type(res$success, "logical")
    expect_length(res$success, 1)
    expect_false(is.na(res$success))
    expect_identical(res$success, what == "optimal", label = what)
    expect_identical(anyNA(res$x), what != "optimal", label = what)
    expect_identical(is.na(res$value), what != "optimal", label = what)
    # The rest of section 5's fields, and in its order.
    expect_named(
      res,
      c(
        "x",
        "value",
        "status",
        "success",
        "duals",
        "active",
        "regularised",
        "iterations",
        "nodes",
        "solve_time",
        "setup_time",
        "code"
      )
    )
    expect_type(res$duals, "double")
    expect_length(res$duals, length(res$active))
    expect_type(res$active, "logical")
    expect_type(res$regularised, "logical")
    expect_false(is.na(res$regularised))
    expect_type(res$iterations, "integer")
    expect_type(res$nodes, "integer")
    expect_type(res$solve_time, "double")
    expect_type(res$setup_time, "double")
    expect_type(res$code, "integer")
  }
  expect_length(results$optimal$duals, 3)
  expect_length(results$infeasible$duals, 4)
})

test_that("a hostile session solves the same problem the same", {
  withr::local_seed(7)
  p <- random_convex_qp(8, 5, n_eq = 2)
  names(p$f) <- paste0("x", 1:8)
  before <- untimed(solve_checked(p))
  msg <- tryCatch(
    qp_solve(diag(2), c(1, 1), lower = c(0, 3.25), upper = 2.5),
    error = conditionMessage
  )
  withr::local_locale(c(LC_COLLATE = "C", LC_CTYPE = "C"))
  withr::local_options(OutDec = ",", scipen = -5, digits = 3)
  expect_identical(untimed(solve_checked(p)), before)
  # Messages write numbers with a full stop and all their digits.
  hostile <- tryCatch(
    qp_solve(diag(2), c(1, 1), lower = c(0, 3.25), upper = 2.5),
    error = conditionMessage
  )
  expect_identical(hostile, msg)
  expect_match(hostile, "3.25 > 2.5", fixed = TRUE)
})
