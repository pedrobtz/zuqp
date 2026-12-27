# Binary constraints (design sections 5, 6 and 7, D16 to D19). The oracle
# is enumeration (helper-binary.R): every assignment of the binaries to their
# sides, the continuous problem left solved by quadprog, by vertex
# enumeration for an LP, or by qp_solve() with its own KKT residuals checked
# for a singular H; and for the knapsack its published optimum and every
# subset of its items. Each loop collects what differs and asserts once,
# which keeps the file cheap under gctorture.

test_that("MIQPs with a positive definite H reach the enumerated optimum", {
  withr::local_seed(41)
  bad <- character()
  for (j in 1:5) {
    p <- random_miqp(n = 5, nb = 3, r = 2)
    ora <- enumerate_binaries(p, p$binary, leaf = quadprog_leaf)
    res <- solve_binary(p)
    d <- binary_diff(res, ora, p$lower, p$upper, p$binary)
    if (!identical(res$status, "optimal")) {
      d <- c(d, res$status)
    }
    if (length(d)) bad <- c(bad, sprintf("problem %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("MIQPs with a singular H reach the enumerated optimum's value", {
  # The regularised relaxations make optimal_inexact routine here, which is
  # a success with binaries (D18); x is not unique, so only the value is
  # compared, to 1e-6 (design section 5: within 1.6e-8 in the expert's
  # probes, a tolerance with room).
  withr::local_seed(43)
  bad <- character()
  for (j in 1:4) {
    p <- random_miqp(n = 5, nb = 3, r = 2, rank = 2)
    ora <- enumerate_binaries(p, p$binary, leaf = kkt_leaf)
    res <- solve_binary(p)
    d <- binary_diff(
      res,
      ora,
      p$lower,
      p$upper,
      p$binary,
      tol = 1e-6,
      x_tol = Inf
    )
    if (!res$regularised) {
      d <- c(d, "not regularised")
    }
    if (length(d)) bad <- c(bad, sprintf("problem %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("a knapsack reaches its known optimum", {
  # Burkardt's KNAPSACK_01 set P01: ten items, capacity 165, the optimum 309
  # with items 1, 2, 3, 4 and 6; as an MILP, the minimum of -profit. Every
  # one of the 1024 subsets is weighed too.
  w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
  profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
  subsets <- as.matrix(expand.grid(rep(list(0:1), 10)))
  fits <- as.vector(subsets %*% w) <= 165
  best <- max(as.vector(subsets %*% profit)[fits])
  res <- qp_solve(
    NULL,
    -profit,
    A = matrix(w, 1),
    bl = -Inf,
    bu = 165,
    binary = 1:10
  )
  expect_identical(
    list(
      best = best,
      success = res$success,
      x = res$x,
      value = res$value,
      active = res$active,
      duals = res$duals,
      branched = res$nodes > 1L
    ),
    list(
      best = 309,
      success = TRUE,
      x = c(1, 1, 1, 1, 0, 1, 0, 0, 0, 0),
      value = -309,
      active = rep(NA, 11),
      duals = rep(NA_real_, 11),
      branched = TRUE
    )
  )
})

test_that("binaries with no bounds take 0 and 1", {
  # D17: the same problem with the bounds written as 0 and 1 gives the same
  # result, to the bit; and by enumeration over {0, 1}.
  withr::local_seed(47)
  bad <- character()
  for (j in 1:3) {
    p <- random_miqp(n = 4, nb = 2, r = 2, zero_one = TRUE)
    free <- p
    free$lower[p$binary] <- -Inf
    free$upper[p$binary] <- Inf
    a <- untimed(solve_binary(p))
    b <- untimed(solve_binary(free))
    ora <- enumerate_binaries(free, free$binary, leaf = quadprog_leaf)
    d <- binary_diff(b, ora, p$lower, p$upper, p$binary)
    if (!identical(a, b)) {
      d <- c(d, "not the 0, 1 problem's result")
    }
    if (length(d)) bad <- c(bad, sprintf("problem %d: %s", j, toString(d)))
  }
  # A logical binary is the same set as its indices.
  p <- random_miqp(n = 4, nb = 2, r = 1)
  by_index <- untimed(solve_binary(p))
  p$binary <- c(TRUE, TRUE, FALSE, FALSE)
  if (!identical(untimed(solve_binary(p)), by_index)) {
    bad <- c(bad, "logical binary")
  }
  expect_identical(bad, character())
})

test_that("binary rows take one of their sides", {
  # A_i x in {bl_i, bu_i} for the binary rows, nothing between (D17); the
  # rows are not snapped (D20), so they hold to primal_tol.
  withr::local_seed(53)
  bad <- character()
  for (j in 1:4) {
    p <- random_miqp(n = 4, nb = 0, r = 3)
    p$binary <- NULL
    p$binary_rows <- c(1L, 3L)
    ora <- enumerate_binaries(
      p,
      binary_rows = p$binary_rows,
      leaf = quadprog_leaf
    )
    res <- solve_binary(p)
    d <- binary_diff(res, ora, p$lower, p$upper, integer())
    at <- as.vector(p$A %*% res$x)[p$binary_rows]
    gap <- pmin(abs(at - p$bl[p$binary_rows]), abs(at - p$bu[p$binary_rows]))
    if (isTRUE(res$success) && max(gap) > 1e-6) {
      d <- c(d, "a row between its sides")
    }
    if (length(d)) bad <- c(bad, sprintf("problem %d: %s", j, toString(d)))
  }
  # A binary bound and a binary row together.
  p <- random_miqp(n = 4, nb = 1, r = 2)
  p$binary_rows <- 2L
  ora <- enumerate_binaries(p, p$binary, p$binary_rows, leaf = quadprog_leaf)
  d <- binary_diff(solve_binary(p), ora, p$lower, p$upper, p$binary)
  if (length(d)) {
    bad <- c(bad, sprintf("bound and row: %s", toString(d)))
  }
  expect_identical(bad, character())
})

test_that("an MILP reaches the enumerated optimum", {
  # H = NULL with binaries (D19): the leaves are LPs, solved by enumerating
  # their vertices.
  withr::local_seed(59)
  bad <- character()
  for (j in 1:4) {
    p <- random_miqp(n = 4, nb = 2, r = 2)
    p$H <- NULL
    ora <- enumerate_binaries(p, p$binary, leaf = lp_leaf)
    res <- solve_binary(p)
    d <- binary_diff(res, ora, p$lower, p$upper, p$binary, x_tol = 1e-6)
    if (!res$regularised) {
      d <- c(d, "not regularised")
    }
    if (length(d)) bad <- c(bad, sprintf("problem %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("a binary model after updates of the sides is the enumerated optimum", {
  # The binary set is fixed for the model's life and its sides are
  # updatable (D17), with presolve rerun on each update (design section 5).
  # Each warm solve is compared with the enumeration of the updated problem
  # and with its cold solve.
  withr::local_seed(61)
  s <- qp_settings(presolve = TRUE)
  p <- random_miqp(n = 5, nb = 2, r = 2)
  p$binary_rows <- 1L
  # Row 1's sides about where the binaries' point is, so both stay feasible.
  m <- model_binary(p, s)
  bad <- character()
  for (j in 1:5) {
    changes <- switch(
      j %% 3 + 1,
      list(
        lower = p$lower - stats::runif(5, 0, 0.5),
        upper = p$upper + stats::runif(5, 0, 0.5)
      ),
      list(
        bl = p$bl - stats::runif(2, 0, 0.5),
        bu = p$bu + stats::runif(2, 0, 0.5)
      ),
      list(f = 5 * stats::rnorm(5))
    )
    update_with(m, changes)
    p <- updated(p, changes)
    ora <- enumerate_binaries(p, p$binary, p$binary_rows, leaf = quadprog_leaf)
    warm <- qp_solve_model(m)
    cold <- solve_binary(p, s)
    d <- binary_diff(warm, ora, p$lower, p$upper, p$binary)
    if (rel_err(warm$value, cold$value) > 1e-8) {
      d <- c(d, "not the cold value")
    }
    if (length(d)) bad <- c(bad, sprintf("update %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("an infinite side on a binary bound or row is refused", {
  # DAQP would relax it and report optimal (design section 6), so zuqp
  # refuses it, in qp_solve(), qp_model() and qp_update().
  args <- valid_args()
  refused <- list(
    "binary, upper Inf" = list(binary = 1, upper = c(Inf, 2)),
    "binary, lower -Inf" = list(binary = 2, lower = c(0, -Inf)),
    "binary row, bu Inf" = list(binary_rows = 1, bu = Inf),
    "binary row, bl -Inf" = list(binary_rows = 1, bl = -Inf)
  )
  got <- character()
  for (what in names(refused)) {
    a <- utils::modifyList(args, refused[[what]])
    got[[paste("qp_solve", what)]] <- outcome_class(do.call(qp_solve, a))
    got[[paste("qp_model", what)]] <- outcome_class(do.call(qp_model, a))
  }
  # An update that would give a binary an infinite side is refused, and the
  # model is left as it was: it solves as its twin, given nothing.
  p <- valid_args()
  p$binary <- 1L
  p$binary_rows <- 1L
  m <- model_binary(p)
  control <- model_binary(p)
  qp_solve_model(m)
  qp_solve_model(control)
  updates <- list(
    "upper Inf" = list(upper = c(Inf, 2)),
    "lower -Inf" = list(lower = c(-Inf, 0)),
    "bu Inf" = list(bu = Inf),
    "bl -Inf" = list(bl = -Inf),
    "f and bu Inf" = list(f = c(5, 5), bu = Inf)
  )
  for (what in names(updates)) {
    got[[paste("qp_update", what)]] <- outcome_class(update_with(
      m,
      updates[[what]]
    ))
  }
  expect_identical(
    got,
    setNames(rep("zuqp_invalid_argument", length(got)), names(got))
  )
  expect_identical(untimed(qp_solve_model(m)), untimed(qp_solve_model(control)))
  # The variable that is not binary may still lose a side.
  qp_update(m, upper = c(2, Inf))
  expect_true(qp_solve_model(m)$success)
})

test_that("after branch and bound duals and active are NA, and success follows D18", {
  # D16: the final working set is not the incumbent's. D18: optimal_inexact
  # is a success with binaries, feasible never; without binaries the same
  # optimal_inexact is none.
  p <- qp_problem(diag(2), c(-0.3, -0.8))
  p$binary <- 1:2
  res <- solve_binary(p)
  q <- box_problem()
  q$binary <- 1L
  codes <- c(1L, 4L, 5L, 2L, 3L, -1L)
  made <- lapply(codes, function(code) made_up_result(q, code, x = c(0.5, 1)))
  expect_identical(
    list(
      solve = res[c("status", "x", "duals", "active")],
      success = vapply(made, `[[`, TRUE, "success"),
      no_duals = vapply(
        made,
        function(r) all(is.na(r$duals)) && all(is.na(r$active)),
        TRUE
      ),
      without = made_up_result(box_problem(), 4L, x = c(0.5, 1))$success
    ),
    list(
      solve = list(
        status = "optimal",
        x = c(0, 1),
        duals = rep(NA_real_, 2),
        active = rep(NA, 2)
      ),
      success = c(TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
      no_duals = rep(TRUE, 6),
      without = FALSE
    )
  )
})

test_that("each binary within primal_tol of a side is snapped to it", {
  # D20 after branch and bound: the binary bound only, to the nearer side,
  # at primal_tol and not past it; the other bound is left alone. A power of
  # two as primal_tol keeps every distance exact.
  q <- qp_problem(diag(2), c(-1, -1), lower = c(0, 0), upper = c(1, 1))
  q$binary <- 1L
  tol <- 2^-20
  s <- qp_settings(primal_tol = tol)
  snapped <- function(x, settings = s) {
    made_up_result(q, 1L, x = x, settings = settings)$x
  }
  # And a solve's binaries are on their sides exactly (the knapsack above
  # too).
  withr::local_seed(67)
  p <- random_miqp(n = 4, nb = 3, r = 1)
  res <- solve_binary(p)
  expect_identical(
    list(
      at_upper = snapped(c(1 - tol, 1 - tol)),
      at_lower = snapped(c(tol, 0.5)),
      past_upper = snapped(c(1 - 2 * tol, 0.5)),
      past_lower = snapped(c(2 * tol, 0.5)),
      tighter = snapped(c(1 - tol, 0.5), qp_settings(primal_tol = tol / 2)),
      solve = all(res$x[1:3] == p$lower[1:3] | res$x[1:3] == p$upper[1:3])
    ),
    list(
      at_upper = c(1, 1 - tol),
      at_lower = c(0, 0.5),
      past_upper = c(1 - 2 * tol, 0.5),
      past_lower = c(2 * tol, 0.5),
      tighter = c(1 - tol, 0.5),
      solve = TRUE
    )
  )
})

test_that("binary sides that are equal make an equality", {
  # sense 5, not 16 (test-mapping.R): the solve holds it, and when every
  # binary is an equality there is no branch and bound, so there are duals
  # (design section 6), the analytic ones of H x + f + duals = 0.
  p <- qp_problem(diag(2), c(-1, -1), lower = c(0.5, 0), upper = c(0.5, 1))
  p$binary <- 1:2
  both <- solve_binary(p)
  p$upper <- c(0.5, 2)
  p$binary <- 1L
  one <- solve_binary(p)
  expect_identical(
    list(
      both = c(both[c("success", "x")], duals = list(is.na(both$duals))),
      one = one[c("success", "x", "duals", "active")]
    ),
    list(
      both = list(success = TRUE, x = c(0.5, 1), duals = c(TRUE, TRUE)),
      one = list(
        success = TRUE,
        x = c(0.5, 1),
        duals = c(0.5, 0),
        active = c(TRUE, FALSE)
      )
    )
  )
})

test_that("binary and binary_rows refuse what is not a set of indices", {
  bad <- list(
    binary = list(
      NA,
      NA_real_,
      "1",
      0,
      3,
      1.5,
      Inf,
      -1,
      .Machine$integer.max + 1,
      c(1, 1),
      c(TRUE, NA),
      TRUE,
      c(TRUE, FALSE, TRUE),
      factor("1"),
      matrix(1L),
      list(1)
    ),
    binary_rows = list(NA, 0, 2, 1.5, c(1, 1), c(TRUE, FALSE), factor("1"), "1")
  )
  got <- character()
  for (name in names(bad)) {
    for (value in bad[[name]]) {
      a <- valid_args()
      a[name] <- list(value)
      label <- paste(name, "=", deparse(value))
      got[[paste("qp_solve", label)]] <- outcome_class(do.call(qp_solve, a))
      got[[paste("qp_model", label)]] <- outcome_class(do.call(qp_model, a))
    }
  }
  # binary_rows needs rows of A.
  got[["no rows"]] <- outcome_class(
    qp_solve(diag(2), c(1, 1), lower = 0, upper = 1, binary_rows = 1)
  )
  expect_identical(
    got,
    setNames(rep("zuqp_invalid_argument", length(got)), names(got))
  )
  # Empty sets are no binaries: a plain solve, with duals. And the binary
  # set is fixed for a model's life: qp_update() has no argument for it,
  # which is R's own unused-argument error.
  duals <- vapply(
    list(integer(), logical(2), NULL),
    function(none) {
      !anyNA(
        qp_solve(diag(2), c(-1, -1), lower = 0, upper = 2, binary = none)$duals
      )
    },
    TRUE
  )
  m <- qp_model(diag(2), c(-1, -1), lower = 0, upper = 1, binary = 1)
  expect_identical(
    list(duals = duals, update = outcome_class(qp_update(m, binary = 2))),
    list(duals = rep(TRUE, 3), update = "simpleError")
  )
})
