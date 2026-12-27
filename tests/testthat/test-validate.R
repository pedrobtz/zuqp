# Refusals (design sections 6, 8 and 10, D22): each invalid argument is a
# zuqp_invalid_argument, raised from qp_solve()'s own call, and nothing is
# solved. The valid call they start from is valid_args()
# (helper-problems.R); each case changes one argument.

test_that("the valid call the refusals start from is valid", {
  res <- do.call(qp_solve, valid_args())
  expect_identical(res$status, "optimal")
  expect_equal(res$x, c(1, 1), tolerance = 1e-14)
})

test_that("each argument refuses NA and NaN", {
  na_cases <- list(
    H = list(matrix(c(1, NA, NA, 1), 2), matrix(c(NaN, 0, 0, 1), 2)),
    f = list(c(NA, 1), c(1, NaN), c(NA_integer_, 1L)),
    A = list(matrix(c(1, NA), 1), matrix(c(NaN, 1), 1)),
    bl = list(NA, NaN, NA_real_, NA_integer_),
    bu = list(NA, NaN),
    lower = list(c(0, NA), c(NaN, 0), NA_real_),
    upper = list(c(2, NA), c(NaN, 2), NA_real_)
  )
  for (name in names(na_cases)) {
    for (value in na_cases[[name]]) {
      expect_error(
        solve_with(name, value),
        class = "zuqp_invalid_argument",
        label = paste(name, "=", deparse(value))
      )
    }
  }
})

test_that("H, f and A refuse infinite entries", {
  for (bad in c(Inf, -Inf)) {
    expect_error(
      solve_with("H", matrix(c(bad, 0, 0, 1), 2)),
      class = "zuqp_invalid_argument"
    )
    expect_error(solve_with("f", c(1, bad)), class = "zuqp_invalid_argument")
    expect_error(
      solve_with("A", matrix(c(1, bad), 1)),
      class = "zuqp_invalid_argument"
    )
  }
})

test_that("H must be a square numeric matrix with at least one row", {
  bad_H <- list(
    "a vector" = c(1, 1),
    "a data frame" = data.frame(a = c(1, 0), b = c(0, 1)),
    "a list" = list(1, 0, 0, 1),
    "a character matrix" = matrix(c("1", "0", "0", "1"), 2),
    "a logical matrix" = diag(2) == 1,
    "a complex matrix" = diag(2) + 0i,
    "a 2 by 3 matrix" = matrix(1, 2, 3),
    "a 2 by 2 by 1 array" = array(diag(2), c(2, 2, 1)),
    "a 0 by 0 matrix" = matrix(0, 0, 0),
    "a string" = "diag(2)",
    "a function" = diag
  )
  for (what in names(bad_H)) {
    expect_error(
      solve_with("H", bad_H[[what]]),
      class = "zuqp_invalid_argument",
      label = what
    )
  }
})

test_that("H must be symmetric", {
  # Past 1e-10 of its largest entry; the straddle is in test-limits.R.
  expect_error(
    solve_with("H", matrix(c(1, 0.5, 0, 1), 2)),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    solve_with("H", matrix(c(1, 1e-9, 0, 1), 2)),
    class = "zuqp_invalid_argument"
  )
})

test_that("f must be a numeric vector of length n", {
  bad_f <- list(
    "too long" = c(1, 2, 3),
    "too short" = 1,
    "empty" = double(),
    "a character vector" = c("1", "2"),
    "a logical vector" = c(TRUE, FALSE),
    "a factor" = factor(c(1, 2)),
    "a Date" = as.Date(c(1, 2)),
    "a list" = list(1, 2),
    "a 2 by 2 matrix" = matrix(1, 2, 2),
    "a complex vector" = c(1, 2) + 0i
  )
  for (what in names(bad_f)) {
    expect_error(
      solve_with("f", bad_f[[what]]),
      class = "zuqp_invalid_argument",
      label = what
    )
  }
})

test_that("A must be a numeric matrix with n columns", {
  bad_A <- list(
    "a vector" = c(1, 1),
    "a data frame" = data.frame(a = 1, b = 1),
    "a character matrix" = matrix("1", 1, 2),
    "a logical matrix" = matrix(TRUE, 1, 2),
    "a 1 by 3 matrix" = matrix(1, 1, 3),
    "a 1 by 1 matrix" = matrix(1, 1, 1),
    "a 1 by 2 by 1 array" = array(1, c(1, 2, 1)),
    "a list" = list(1, 1)
  )
  for (what in names(bad_A)) {
    expect_error(
      solve_with("A", bad_A[[what]]),
      class = "zuqp_invalid_argument",
      label = what
    )
  }
})

test_that("bounds and sides must be numeric, of full length or 1", {
  bad_side <- list(
    "a character side" = "0",
    "a logical side" = TRUE,
    "a factor" = factor(0),
    "a list" = list(0),
    "empty" = double()
  )
  for (name in c("bl", "bu", "lower", "upper")) {
    for (what in names(bad_side)) {
      expect_error(
        solve_with(name, bad_side[[what]]),
        class = "zuqp_invalid_argument",
        label = paste(name, what)
      )
    }
  }
  # Neither the bounds' length 2 nor the rows' length 1, nor 3.
  expect_error(solve_with("bl", c(0, 0)), class = "zuqp_invalid_argument")
  expect_error(solve_with("bu", c(3, 3)), class = "zuqp_invalid_argument")
  expect_error(solve_with("lower", c(0, 0, 0)), class = "zuqp_invalid_argument")
  expect_error(solve_with("upper", c(2, 2, 2)), class = "zuqp_invalid_argument")
})

test_that("a lower side above its upper side is refused, on a row or a bound", {
  expect_error(
    solve_with("bl", 4),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    solve_with("lower", c(0, 3)),
    class = "zuqp_invalid_argument"
  )
  # Only the side that crosses matters: one element of two.
  expect_error(
    solve_with("upper", c(2, -1)),
    class = "zuqp_invalid_argument"
  )
  # By the smallest amount a double can cross.
  expect_error(
    solve_with("bl", 3 * (1 + .Machine$double.eps)),
    class = "zuqp_invalid_argument"
  )
  # Equal sides are an equality, not a crossing.
  expect_identical(solve_with("bl", 3)$status, "optimal")
})

test_that("a lower side of Inf and an upper side of -Inf are refused", {
  expect_error(solve_with("bl", Inf), class = "zuqp_invalid_argument")
  expect_error(solve_with("lower", c(0, Inf)), class = "zuqp_invalid_argument")
  expect_error(solve_with("bu", -Inf), class = "zuqp_invalid_argument")
  expect_error(solve_with("upper", c(-Inf, 2)), class = "zuqp_invalid_argument")
  # Even with the other side infinite too, so that bl > bu does not catch
  # it.
  expect_error(
    solve_with("lower", Inf, upper = Inf),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    solve_with("bu", -Inf, bl = -Inf),
    class = "zuqp_invalid_argument"
  )
})

test_that("a finite side at DAQP's infinity, 1e30, or beyond is refused", {
  # Each bound argument at both signs; the straddle is in test-limits.R.
  for (big in c(1e30, 5e300, .Machine$double.xmax)) {
    expect_error(solve_with("bu", big), class = "zuqp_invalid_argument")
    expect_error(
      solve_with("upper", c(big, 2)),
      class = "zuqp_invalid_argument"
    )
    expect_error(
      solve_with("bl", -big, bu = Inf),
      class = "zuqp_invalid_argument"
    )
    expect_error(
      solve_with("lower", c(0, -big)),
      class = "zuqp_invalid_argument"
    )
  }
})

test_that("a side for rows A does not have is refused", {
  for (A in list(NULL, matrix(0, 0, 2))) {
    expect_error(
      solve_with("A", A, bl = -1, bu = NULL),
      class = "zuqp_invalid_argument"
    )
    expect_error(
      solve_with("A", A, bl = NULL, bu = 1),
      class = "zuqp_invalid_argument"
    )
    # Without sides it is no rows at all.
    expect_identical(
      solve_with("A", A, bl = NULL, bu = NULL)$status,
      "optimal"
    )
  }
})

test_that("H = NULL needs f", {
  expect_error(
    qp_solve(NULL, NULL, lower = 0),
    class = "zuqp_invalid_argument"
  )
  # And then f decides n, so A must agree with it.
  expect_error(
    qp_solve(NULL, c(1, 1), A = matrix(1, 1, 3), bl = 0),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(NULL, double(), lower = 0),
    class = "zuqp_invalid_argument"
  )
})

test_that("settings must come from qp_settings()", {
  bad_settings <- list(
    "NULL" = NULL,
    "a plain list" = unclass(qp_settings()),
    "a list with the class only" = structure(list(), class = "zuqp_settings"),
    "fields out of order" = structure(
      rev(unclass(qp_settings())),
      class = "zuqp_settings"
    ),
    "a field too many" = structure(
      c(unclass(qp_settings()), polish = 1),
      class = "zuqp_settings"
    ),
    "a number" = 1e-6
  )
  for (what in names(bad_settings)) {
    expect_error(
      solve_with("settings", bad_settings[[what]]),
      class = "zuqp_invalid_argument",
      label = what
    )
  }
})

test_that("a refusal has zuqp's classes and qp_solve()'s call", {
  cnd <- tryCatch(
    qp_solve(diag(2), c(1, NA)),
    error = identity
  )
  expect_identical(
    class(cnd),
    c("zuqp_invalid_argument", "zuqp_error", "error", "condition")
  )
  expect_identical(conditionCall(cnd), quote(qp_solve(diag(2), c(1, NA))))
  cnd <- tryCatch(
    qp_solve(diag(2), c(1, 1), settings = list()),
    error = identity
  )
  expect_s3_class(cnd, "zuqp_invalid_argument")
  expect_identical(conditionCall(cnd)[[1]], quote(qp_solve))
})

test_that("refusal messages say what is wrong", {
  expect_snapshot(error = TRUE, {
    qp_solve(diag(2), c(1, NA))
    qp_solve(matrix(c(1, 0.5, 0, 1), 2), c(1, 1))
    qp_solve(diag(2), c(1, 1), lower = c(0, 3), upper = 2)
    qp_solve(diag(2), c(1, 1), upper = 1e30)
    qp_solve(diag(2), c(1, 1), bl = 0)
    qp_solve(NULL, NULL)
    qp_solve(diag(2), c(1, 1), A = c(1, 1), bl = 0)
  })
})
