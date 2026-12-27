# Design section 6, row by row: what src/zqp_pack.c hands DAQP, read back
# through zqp_test_pack (daqp_view()), against the table; then the solve
# each row implies, against its analytic solution.

test_that("bounds are DAQP's first n constraints, ms = n, the rows after", {
  A <- rbind(c(1, 2, 3), c(4, 5, 6))
  p <- qp_problem(
    diag(3),
    c(1, 2, 3),
    A = A,
    bl = c(-1, -2),
    bu = c(1, 2),
    lower = c(-3, -4, -5),
    upper = c(3, 4, 5)
  )
  v <- daqp_view(p)
  expect_identical(v$n, 3L)
  expect_identical(v$ms, 3L)
  expect_identical(v$m, 5L)
  expect_identical(v$blower, c(-3, -4, -5, -1, -2))
  expect_identical(v$bupper, c(3, 4, 5, 1, 2))
  expect_identical(v$sense, rep(0L, 5))
  # DAQP reads A row-major: row i is A[i, ].
  expect_identical(v$A, c(1, 2, 3, 4, 5, 6))
  expect_identical(v$A, as.vector(t(A)))
  expect_identical(v$f, c(1, 2, 3))
  expect_identical(v$H, as.vector(diag(3)))
})

test_that("an unbounded side is DAQP's infinity, 1e30, with its sign", {
  p <- qp_problem(
    diag(2),
    c(1, 1),
    A = matrix(1, 2, 2),
    bl = c(-Inf, 0),
    bu = c(1, Inf),
    lower = c(-Inf, 0),
    upper = c(2, Inf)
  )
  v <- daqp_view(p)
  expect_identical(v$blower, c(-1e30, 0, -1e30, 0))
  expect_identical(v$bupper, c(2, 1e30, 1, 1e30))
  # NULL bounds are both sides unbounded, on every bound or row.
  v <- daqp_view(qp_problem(diag(2), c(1, 1), A = matrix(1, 1, 2)))
  expect_identical(v$ms, 2L)
  expect_identical(v$blower, rep(-1e30, 3))
  expect_identical(v$bupper, rep(1e30, 3))
})

test_that("equal sides are an equality, sense 5, on a bound or a row", {
  p <- qp_problem(
    diag(3),
    c(1, 1, 1),
    A = rbind(c(1, 1, 1), c(1, -1, 0)),
    bl = c(1, -1),
    bu = c(1, 2),
    lower = c(0, 0.5, -Inf),
    upper = c(1, 0.5, Inf)
  )
  v <- daqp_view(p)
  # DAQP_ACTIVE + DAQP_IMMUTABLE, from constants.h.
  expect_identical(v$sense, c(0L, 5L, 0L, 5L, 0L))
})

test_that("binary is sense 16 on bounds, binary_rows on rows, 0 and 1 by default", {
  # Design section 6 and D17: DAQP_BINARY from constants.h on the bound
  # rows 1..n and on the general rows after them; a binary with neither
  # bound given takes 0 and 1; equal sides are an equality, sense 5, which
  # is what a binary with one value is (the binary row 2 here).
  p <- qp_problem(
    diag(4),
    rep(1, 4),
    A = rbind(c(1, 1, 0, 0), c(0, 0, 1, 1)),
    bl = c(-1, 0),
    bu = c(1, 0),
    lower = c(-2, -Inf, 0.5, 0),
    upper = c(3, Inf, 0.5, 1)
  )
  p$binary <- 1:2
  p$binary_rows <- 1:2
  v <- daqp_view(p)
  # The same as logical vectors; and without binaries, no flag.
  logical_form <- p
  logical_form$binary <- c(TRUE, TRUE, FALSE, FALSE)
  logical_form$binary_rows <- c(TRUE, TRUE)
  none <- p
  none$binary <- NULL
  none$binary_rows <- NULL
  w <- daqp_view(none)
  # Binaries that are all equalities leave no branch and bound.
  q <- qp_problem(diag(2), c(1, 1), lower = c(0.5, 1), upper = c(0.5, 1))
  q$binary <- 1:2
  expect_identical(
    list(
      sense = v$sense,
      blower = v$blower,
      bupper = v$bupper,
      has_binary = v$has_binary,
      logical_form = daqp_view(logical_form)$sense,
      none = list(w$sense, w$has_binary),
      equalities = daqp_view(q)$has_binary
    ),
    list(
      sense = c(16L, 16L, 5L, 0L, 16L, 5L),
      blower = c(-2, 0, 0.5, 0, -1, 0),
      bupper = c(3, 1, 0.5, 1, 1, 0),
      has_binary = TRUE,
      logical_form = c(16L, 16L, 5L, 0L, 16L, 5L),
      none = list(c(0L, 0L, 5L, 0L, 0L, 5L), FALSE),
      equalities = FALSE
    )
  )
})

test_that("f = NULL is a zero vector, never a null pointer", {
  v <- daqp_view(qp_problem(diag(2), NULL, lower = 1))
  expect_identical(v$f, c(0, 0))
  # And the solve is that of f = 0.
  res <- solve_checked(qp_problem(diag(2), NULL, lower = 1))
  expect_identical(res$x, c(1, 1))
  expect_identical(res$value, 1)
})

test_that("no A, and an A with no rows, are no rows", {
  for (A in list(NULL, matrix(0, 0, 2))) {
    v <- daqp_view(qp_problem(diag(2), c(1, 1), A = A, lower = 0))
    expect_identical(v$m, 2L)
    expect_identical(v$A, double())
  }
})

test_that("H = NULL is a linear program, with no H passed", {
  v <- daqp_view(qp_problem(NULL, c(1, 2), lower = 0, upper = 1))
  expect_null(v$H)
  expect_identical(v$f, c(1, 2))
  # min x1 + 2 x2 on the unit box is the origin, a vertex.
  res <- solve_checked(qp_problem(NULL, c(1, 2), lower = 0, upper = 1))
  expect_identical(res$status, "optimal")
  expect_identical(res$x, c(0, 0))
  expect_identical(res$duals, c(-1, -2))
  expect_true(res$regularised)
  # Unbounded below is unbounded, not an error.
  res <- qp_solve(NULL, c(-1, 1), lower = 0)
  expect_identical(res$status, "unbounded")
  expect_false(res$success)
})

test_that("each mapping row gives its analytic solution", {
  # min 1/2 |x - c|^2 with c = (2, -2, 3): the solution is c clamped to the
  # bounds, then moved onto the equality.
  target <- c(2, -2, 3)
  H <- diag(3)
  f <- -target

  # A bound on one side only: x1 <= 1, x2 >= -1, x3 free.
  res <- solve_checked(
    qp_problem(H, f, lower = c(-Inf, -1, -Inf), upper = c(1, Inf, Inf))
  )
  expect_identical(res$x, c(1, -1, 3))
  expect_identical(res$active, c(TRUE, TRUE, FALSE))
  expect_identical(res$duals, c(1, -1, 0))

  # An equality on a bound: lower == upper fixes x2 at 0.
  res <- solve_checked(qp_problem(
    H,
    f,
    lower = c(-Inf, 0, -Inf),
    upper = c(Inf, 0, Inf)
  ))
  expect_identical(res$x, c(2, 0, 3))
  expect_identical(res$active, c(FALSE, TRUE, FALSE))
  expect_equal(res$duals, c(0, -2, 0), tolerance = 1e-14)

  # An equality row, bl == bu: x1 + x2 + x3 = 0 projects c onto the plane.
  res <- solve_checked(
    qp_problem(H, f, A = matrix(1, 1, 3), bl = 0, bu = 0)
  )
  expect_equal(res$x, target - mean(target), tolerance = 1e-14)
  expect_equal(res$duals, c(0, 0, 0, mean(target)), tolerance = 1e-14)

  # A two-sided row, inactive and active: -1 <= x1 - x2 <= 3 holds c's
  # x1 - x2 = 4 at its upper side 3.
  res <- solve_checked(
    qp_problem(H, f, A = matrix(c(1, -1, 0), 1), bl = -1, bu = 3)
  )
  expect_equal(res$x, c(1.5, -1.5, 3), tolerance = 1e-14)
  expect_identical(res$active, c(FALSE, FALSE, FALSE, TRUE))
  expect_equal(res$duals, c(0, 0, 0, 0.5), tolerance = 1e-14)
  # Unbounded sides of a row are no constraint at all.
  res <- solve_checked(
    qp_problem(H, f, A = matrix(c(1, -1, 0), 1), bl = -Inf, bu = Inf)
  )
  expect_equal(res$x, target, tolerance = 1e-14)
  expect_identical(res$active, c(FALSE, FALSE, FALSE, FALSE))
})
