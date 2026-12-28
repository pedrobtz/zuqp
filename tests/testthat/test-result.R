# format() and print() for zuqp_result: the lines, against hand-written
# expectations for results whose every field is known (made_up_result()
# and small solves), and snapshots for the look as a whole.

test_that("format() gives the status line and one line per field", {
  res <- qp_solve(diag(2), c(-1, -1), lower = 0, upper = 0.5)
  expect_identical(
    format(res),
    c(
      "<zuqp_result> optimal (success)",
      "  x           0.5 0.5",
      "  value       -0.75",
      "  active      2 of 2 constraints",
      "  iterations  3"
    )
  )
})

test_that("a result without success has no (success), and NA fields", {
  res <- qp_solve(diag(2), c(1, 1), A = matrix(0, 1, 2), bl = 1, bu = 1)
  expect_identical(
    format(res),
    c(
      "<zuqp_result> infeasible",
      "  x           NA NA",
      "  value       NA",
      "  active      NA",
      "  iterations  0"
    )
  )
})

test_that("format() names an unknown status's exit flag, and says regularised", {
  p <- box_problem()
  res <- made_up_result(p, 99L, x = c(0.5, 1))
  expect_identical(
    format(res)[[1]],
    "<zuqp_result> unknown (DAQP exit flag 99)"
  )
  res <- made_up_result(p, -100L, x = c(0.5, 1))
  expect_identical(
    format(res)[[1]],
    "<zuqp_result> unknown (DAQP exit flag -100)"
  )
  # box_problem()'s optimum, x1's upper bound active with dual 0.5 (x1 - 1
  # + 0.5 = 0), from the proximal path, which D23 checks.
  res <- made_up_result(
    p,
    1L,
    x = c(0.5, 1),
    lam = c(0.5, 0),
    active = c(TRUE, FALSE),
    lower = c(FALSE, FALSE),
    n_prox = 1L
  )
  out <- format(res)
  expect_identical(out[[4]], "  active       1 of 2 constraints")
  expect_identical(out[[6]], "  regularised  yes")
  expect_length(out, 6)
  # One constraint is singular.
  res <- qp_solve(matrix(1), -1, upper = 0.5)
  expect_identical(format(res)[[4]], "  active      1 of 1 constraint")
})

test_that("format() says when DAQP's optimum failed zuqp's check", {
  # D23: exit flag 1 from the proximal path, at a point that is not a KKT
  # point (box_problem()'s optimum is (0.5, 1), with x1's bound active), is
  # optimal_inexact; the status line names DAQP's flag and the check. So
  # does a branch and bound's incumbent whose leaf's optimum is better by
  # more than 1e-8 of the terms (D18 as amended): x1 binary, x2 = 1.25 where
  # the leaf has 1. DAQP's own optimal_inexact (flag 4) is named as it is,
  # and a success says so.
  p <- box_problem()
  res <- made_up_result(p, 1L, x = c(0.25, 1), n_prox = 1L)
  b <- qp_problem(diag(2), c(-0.3, -1), lower = c(0, -5), upper = c(1, 5))
  b$binary <- 1L
  flagged <- made_up_result(b, 1L, x = c(0, 1.25), n_prox = 1L)
  inexact <- made_up_result(p, 4L, x = c(0.25, 1), n_prox = 1L)
  certified <- made_up_result(b, 4L, x = c(0, 1), n_prox = 1L)
  check <- "<zuqp_result> optimal_inexact (DAQP exit flag 1, failed zuqp's check)"
  expect_identical(
    c(
      format(res)[[1]],
      format(flagged)[[1]],
      format(inexact)[[1]],
      format(certified)[[1]]
    ),
    c(
      check,
      check,
      "<zuqp_result> optimal_inexact",
      "<zuqp_result> optimal_inexact (success)"
    )
  )
})

test_that("x shows its names, and at most eight values", {
  H <- diag(2)
  colnames(H) <- c("a", "b")
  res <- qp_solve(H, c(-1, -2))
  expect_identical(format(res)[[2]], "  x           a = 1, b = 2")
  res <- qp_solve(diag(8), -(1:8))
  expect_identical(format(res)[[2]], "  x           1 2 3 4 5 6 7 8")
  res <- qp_solve(diag(9), -(1:9))
  expect_identical(
    format(res)[[2]],
    "  x           1 2 3 4 5 6 ... (9 values)"
  )
  # Each value formatted alone: a small one does not make the others
  # scientific.
  res <- qp_solve(diag(2), -c(1e-12, 2))
  expect_identical(format(res)[[2]], "  x           1e-12 2")
})

test_that("format() takes digits, and print() passes it on", {
  res <- qp_solve(diag(2), -c(1 / 3, 2 / 3))
  expect_identical(format(res, digits = 3)[[2]], "  x           0.333 0.667")
  expect_identical(
    utils::capture.output(print(res, digits = 2))[[2]],
    "  x           0.33 0.67"
  )
  # Counts are not R's numbers to format: options do not change them.
  withr::local_options(scipen = -5)
  res <- qp_solve(diag(30), rep(1, 30), lower = 0)
  expect_identical(format(res)[[4]], "  active      30 of 30 constraints")
  expect_identical(format(res)[[5]], "  iterations  31")
})

test_that("print() writes format()'s lines and returns the result invisibly", {
  res <- qp_solve(diag(2), c(-1, -1), lower = 0, upper = 0.5)
  out <- utils::capture.output(printed <- withVisible(print(res)))
  expect_false(printed$visible)
  expect_identical(printed$value, res)
  expect_identical(out, format(res))
})

test_that("results print as they look", {
  H <- diag(3)
  colnames(H) <- c("stocks", "bonds", "cash")
  expect_snapshot({
    qp_solve(
      H,
      -c(0.75, 1.25, -1),
      A = matrix(1, 1, 3),
      bl = 1,
      bu = 1,
      lower = 0
    )
    qp_solve(diag(2), c(1, 1), A = matrix(1, 1, 2), bl = 3, upper = 1)
    qp_solve(NULL, c(1, 2), lower = 0, upper = 1)
  })
})
