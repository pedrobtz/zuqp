# Warm equals cold (design sections 7 and 14, roadmap Stage 4): a model
# updated k times gives, at every solve, the x, value, status and duals of
# the cold qp_solve() of the problem as updated, and its own KKT residuals
# pass. The iterations are recorded in the design, not asserted here.
#
# Each loop collects what differs and asserts once at the end: under
# gctorture an expectation per solve costs more than the solve.

test_that("a model's first solve is qp_solve()'s", {
  withr::local_seed(20261227)
  diffs <- character()
  for (i in 1:8) {
    p <- random_convex_qp(sample(2:8, 1), sample(0:6, 1), n_eq = 1)
    d <- warm_cold_diff(p, qp_solve_model(model_of(p)), cold_of(p))
    diffs <- c(diffs, if (length(d)) paste(i, d))
  }
  expect_identical(diffs, character())
})

test_that("warm equals cold for updates of f", {
  withr::local_seed(1)
  out <- warm_cold_sequence("f")
  expect_identical(out$diffs, character())
  expect_true(all(out$statuses == "optimal"))
  expect_gte(out$moved, 20)
})

test_that("warm equals cold for updates of the bounds", {
  withr::local_seed(2)
  out <- warm_cold_sequence("bounds")
  expect_identical(out$diffs, character())
  expect_gte(mean(out$statuses == "optimal"), 0.9)
  # Moving a bound that is not active leaves x where it was.
  expect_gte(out$moved, 12)
})

test_that("warm equals cold for updates of the rows' sides", {
  withr::local_seed(3)
  out <- warm_cold_sequence("rows")
  expect_identical(out$diffs, character())
  expect_gte(mean(out$statuses == "optimal"), 0.9)
  # Moving the sides of a row that is not active leaves x where it was.
  expect_gte(out$moved, 12)
})

test_that("warm equals cold for updates of H", {
  withr::local_seed(4)
  out <- warm_cold_sequence("H")
  expect_identical(out$diffs, character())
  expect_true(all(out$statuses == "optimal"))
  expect_gte(out$moved, 20)
})

test_that("warm equals cold for updates of A", {
  withr::local_seed(5)
  out <- warm_cold_sequence("A")
  expect_identical(out$diffs, character())
  expect_gte(mean(out$statuses == "optimal"), 0.75)
  expect_gte(out$moved, 12)
})

test_that("warm equals cold for every kind of update in turn", {
  withr::local_seed(6)
  out <- warm_cold_sequence(c("f", "bounds", "H", "rows", "A"), k = 10)
  expect_identical(out$diffs, character())
  expect_gte(mean(out$statuses == "optimal"), 0.75)
})

test_that("warm equals cold with every update in one call", {
  withr::local_seed(7)
  diffs <- character()
  for (i in 1:4) {
    p <- random_convex_qp(5, 4, n_eq = 1)
    m <- model_of(p)
    for (j in 1:4) {
      changes <- c(
        random_update(p, "f"),
        random_update(p, "bounds"),
        random_update(p, "H"),
        random_update(p, "A")
      )
      update_with(m, changes)
      p <- updated(p, changes)
      d <- warm_cold_diff(p, qp_solve_model(m), cold_of(p))
      diffs <- c(diffs, if (length(d)) paste(i, j, d))
    }
  }
  expect_identical(diffs, character())
})

test_that("a model that reduces its equalities gives the cold solves too", {
  # eq_reduction = 1 eliminates the equalities of a model at every update
  # (design section 7); the default never does for a model.
  withr::local_seed(8)
  s <- qp_settings(eq_reduction = 1)
  diffs <- character()
  for (i in 1:3) {
    p <- random_convex_qp(6, 4, n_eq = 2)
    m <- model_of(p, s)
    for (j in 1:4) {
      changes <- random_update(p, c("f", "bounds", "H", "rows")[[j]])
      update_with(m, changes)
      p <- updated(p, changes)
      d <- warm_cold_diff(p, qp_solve_model(m), cold_of(p, s))
      diffs <- c(diffs, if (length(d)) paste(i, j, d))
    }
  }
  expect_identical(diffs, character())
})

test_that("a model's x is named as qp_solve() names it, whatever f's names", {
  H <- diag(2)
  dimnames(H) <- list(c("a", "b"), c("a", "b"))
  m <- qp_model(H, c(u = -1, v = -1), lower = 0)
  expect_named(qp_solve_model(m)$x, c("a", "b"))
  m <- qp_model(diag(2), c(u = -1, v = -1), lower = 0)
  expect_named(qp_solve_model(m)$x, c("u", "v"))
  # The names are the model's: an update's f does not rename x.
  qp_update(m, f = c(p = -2, q = -2))
  expect_named(qp_solve_model(m)$x, c("u", "v"))
  expect_null(names(qp_solve_model(qp_model(diag(2), c(-1, -1)))$x))
  # Repeated and non-ASCII names arrive as qp_solve() gives them.
  f <- stats::setNames(c(-1, -1), c("w\u00e9", "w\u00e9"))
  expect_identical(
    names(qp_solve_model(qp_model(diag(2), f))$x),
    names(qp_solve(diag(2), f)$x)
  )
  expect_identical(names(qp_solve_model(qp_model(diag(2), f))$x), names(f))
})

test_that("a model's result has qp_solve()'s fields, types and lengths", {
  p <- qp_problem(
    diag(3),
    c(-1, -2, -3),
    A = matrix(1, 1, 3),
    bl = -Inf,
    bu = 2,
    lower = 0
  )
  warm <- qp_solve_model(model_of(p))
  cold <- cold_of(p)
  expect_s3_class(warm, "zuqp_result")
  expect_identical(names(warm), names(cold))
  expect_identical(lapply(warm, typeof), lapply(cold, typeof))
  expect_identical(lengths(warm), lengths(cold))
  expect_identical(warm$code, 1L)
  expect_identical(format(warm)[[1]], "<zuqp_result> optimal (success)")
})

test_that("a boxed semidefinite model is not unbounded after a bounds update", {
  # zuqp#61: the review's sequence, then 60 random ones of its shape (H =
  # diag(0, 1), costs below 0.01, one bounds update), each warm against
  # cold. Before, warm was "unbounded" with no point where cold and a
  # second warm solve were optimal.
  m <- qp_model(diag(c(0, 1)), c(0.01, 0), lower = 0, upper = 1)
  first <- qp_solve_model(m)
  qp_update(m, lower = -1, upper = 0.5)
  warm <- qp_solve_model(m)
  p <- qp_problem(diag(c(0, 1)), c(0.01, 0), lower = -1, upper = 0.5)
  expect_identical(
    list(first$status, warm_cold_diff(p, warm, cold_of(p)), round(warm$x, 9)),
    list("optimal", character(), c(-1, 0))
  )
  withr::local_seed(61)
  bad <- character()
  for (k in 1:60) {
    f <- stats::runif(2, -0.01, 0.01)
    lo <- stats::runif(2, -2, 0)
    up <- lo + stats::runif(2, 0, 2)
    p <- qp_problem(diag(c(0, 1)), f, lower = lo, upper = up)
    m <- model_of(p)
    qp_solve_model(m)
    lo2 <- stats::runif(2, -2, 0)
    up2 <- lo2 + stats::runif(2, 0, 2)
    qp_update(m, lower = lo2, upper = up2)
    q <- updated(p, list(lower = lo2, upper = up2))
    d <- warm_cold_diff(q, qp_solve_model(m), cold_of(q))
    if (length(d)) bad <- c(bad, paste(k, d, collapse = "; "))
  }
  expect_identical(bad, character())
})

test_that("a model updated to f = 0 is a success at its point", {
  # zuqp#62: with f = 0 and H x = 0 term by term the objective is 0, its
  # minimum, at any feasible x; D23's check had only the warm working
  # set's leftover multipliers to be relative to, and flagged the point.
  # An LP with a row, a singular QP, and an LP with one variable.
  run <- function(p, f0) {
    m <- model_of(p)
    qp_solve_model(m)
    qp_update(m, f = f0)
    r <- qp_solve_model(m)
    list(r$status, r$success, r$value, anyNA(r$duals))
  }
  want <- list("optimal", TRUE, 0, FALSE)
  expect_identical(
    list(
      lp = run(
        qp_problem(NULL, c(-2, -1), matrix(c(1, 1), 1), -Inf, 1, lower = 0),
        c(0, 0)
      ),
      qp = run(
        qp_problem(diag(c(1, 0, 0, 0)), c(-2, -1, 1, 1), lower = -1, upper = 1),
        c(0, 0, 0, 0)
      ),
      one = run(qp_problem(NULL, -3, lower = 0, upper = 2), 0)
    ),
    list(lp = want, qp = want, one = want)
  )
})
