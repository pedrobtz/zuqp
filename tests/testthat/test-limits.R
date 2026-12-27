# Every constant Stage 2 adds, at limit - 1, limit and limit + 1 (the
# shared correctness rules), on each path that reaches it: the symmetry
# tolerance (design section 8), the finite-bound cap (section 6), the
# large-problem warning and the dimension limits (section 11), and
# iter_limit (section 11). Stage 5's: the count of binary bounds and rows
# (D17), and the limits of a branch and bound, time_limit, iter_limit per
# relaxation and the pruning tolerances (D19).

test_that("H is symmetric enough up to 1e-10 of its largest entry, and no further", {
  # A power of two as the scale keeps every product exact.
  for (scale in c(1, 2^20, 2^-20)) {
    at <- function(d) scale * matrix(c(1, d, 0, 1), 2)
    for (d in c(1e-10 * (1 - 1e-6), 1e-10)) {
      res <- qp_solve(at(d), c(-1, -1), lower = 0)
      expect_identical(res$status, "optimal", label = paste(scale, d))
      # And symmetrised: H as DAQP gets it is (H + t(H)) / 2.
      v <- daqp_view(qp_problem(at(d), c(-1, -1), lower = 0))
      expect_identical(v$H, as.vector((at(d) + t(at(d))) / 2))
    }
    expect_error(
      qp_solve(at(1e-10 * (1 + 1e-6)), c(-1, -1), lower = 0),
      class = "zuqp_invalid_argument",
      label = paste(scale, "past")
    )
  }
  # An exactly symmetric H reaches DAQP bit for bit.
  withr::local_seed(11)
  H <- crossprod(matrix(stats::rnorm(16), 4))
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  expect_identical(daqp_view(qp_problem(H, rep(1, 4)))$H, as.vector(H))
})

test_that("a finite side below 1e30 is taken, at 1e30 or above refused", {
  below <- 1e30 * (1 - .Machine$double.eps)
  above <- 1e30 * (1 + .Machine$double.eps)
  expect_lt(below, 1e30)
  expect_gt(above, 1e30)
  # Every side argument, at both signs where its side can hold it.
  cases <- list(
    list(name = "upper", sign = 1, other = list()),
    list(name = "lower", sign = -1, other = list()),
    list(name = "bu", sign = 1, other = list()),
    list(name = "bl", sign = -1, other = list()),
    list(name = "upper", sign = -1, other = list(lower = -Inf)),
    list(name = "lower", sign = 1, other = list(upper = Inf)),
    list(name = "bu", sign = -1, other = list(bl = -Inf)),
    list(name = "bl", sign = 1, other = list(bu = Inf))
  )
  for (case in cases) {
    label <- paste(case$name, case$sign)
    side <- function(v) {
      if (case$name %in% c("lower", "upper")) c(v, 1) else v
    }
    taken <- do.call(
      solve_with,
      c(list(case$name, side(case$sign * below)), case$other)
    )
    expect_s3_class(taken, "zuqp_result")
    for (value in c(1e30, above)) {
      expect_error(
        do.call(
          solve_with,
          c(list(case$name, side(case$sign * value)), case$other)
        ),
        class = "zuqp_invalid_argument",
        label = label
      )
    }
  }
  # The side taken reaches DAQP as given, not as its infinity.
  v <- daqp_view(qp_problem(diag(2), c(1, 1), lower = -below, upper = below))
  expect_identical(v$blower, c(-below, -below))
  expect_identical(v$bupper, c(below, below))
})

test_that("zuqp_large_problem is warned above 5000 variables, not at it", {
  # zqp_prepare() is where qp_solve() warns; H = NULL keeps it cheap.
  for (n in c(4999, 5000)) {
    expect_no_warning(zqp_prepare(NULL, rep(1, n), NULL, NULL, NULL, 0, NULL))
  }
  expect_warning(
    zqp_prepare(NULL, rep(1, 5001), NULL, NULL, NULL, 0, NULL),
    class = "zuqp_large_problem"
  )
  w <- tryCatch(
    zqp_prepare(NULL, rep(1, 5001), NULL, NULL, NULL, 0, NULL),
    warning = identity
  )
  expect_identical(
    class(w),
    c("zuqp_large_problem", "zuqp_warning", "warning", "condition")
  )
  expect_false(inherits(w, "zuqp_error"))
  # From qp_solve() itself, which then solves: the solve is replaced by a
  # recorder, as a dense problem of 5001 variables needs 100 MB.
  seen <- NULL
  local_mocked_bindings(
    zqp_call_solve = function(problem, settings, raw = FALSE) {
      seen <<- length(problem$f)
      "solved"
    }
  )
  for (n in c(5000, 5001)) {
    seen <- NULL
    if (n > 5000) {
      expect_warning(
        out <- qp_solve(NULL, rep(1, n), lower = 0),
        class = "zuqp_large_problem"
      )
    } else {
      expect_no_warning(out <- qp_solve(NULL, rep(1, n), lower = 0))
    }
    expect_identical(out, "solved")
    expect_identical(seen, as.integer(n))
  }
})

test_that("n is at most 46339, the largest DAQP's int sizes hold", {
  expect_no_error(zqp_check_dims(46338, 0, NULL))
  expect_no_error(zqp_check_dims(46339, 0, NULL))
  expect_error(zqp_check_dims(46340, 0, NULL), class = "zuqp_invalid_argument")
  # From qp_solve(), before anything of that size is made: H = NULL with f
  # of length 46340, and a sparse identity H of that order.
  expect_error(
    qp_solve(NULL, rep(1, 46340), lower = 0),
    class = "zuqp_invalid_argument"
  )
  skip_if_not_installed("Matrix")
  expect_error(
    qp_solve(Matrix::Diagonal(46340), NULL),
    class = "zuqp_invalid_argument"
  )
  # 46339 passes the check (and warns; the solve is not run).
  local_mocked_bindings(
    zqp_call_solve = function(problem, settings, raw = FALSE) "solved"
  )
  expect_warning(
    out <- qp_solve(NULL, rep(1, 46339), lower = 0),
    class = "zuqp_large_problem"
  )
  expect_identical(out, "solved")
})

test_that("A's entries and the constraints are at most .Machine$integer.max", {
  big <- .Machine$integer.max
  # n * nrow(A) entries.
  expect_no_error(zqp_check_dims(2, (big - 1) / 2, NULL))
  expect_error(
    zqp_check_dims(2, (big + 1) / 2, NULL),
    class = "zuqp_invalid_argument"
  )
  # n + nrow(A) constraints, where n * nrow(A) is within it.
  expect_no_error(zqp_check_dims(1, big - 1, NULL))
  expect_error(zqp_check_dims(1, big, NULL), class = "zuqp_invalid_argument")
  # From qp_solve(), with sparse A that are never made dense.
  skip_if_not_installed("Matrix")
  # Triplet form, one entry: sparseMatrix()'s compressed form would
  # allocate an int per row.
  tall <- function(rows, cols) {
    methods::new(
      "dgTMatrix",
      i = 0L,
      j = 0L,
      x = 1,
      Dim = as.integer(c(rows, cols))
    )
  }
  expect_error(
    qp_solve(diag(2), c(1, 1), A = tall((big + 1) / 2, 2)),
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve(matrix(1), 1, A = tall(big, 1)),
    class = "zuqp_invalid_argument"
  )
})

test_that("iter_limit stops a solve at its own count, and one more lets it finish", {
  # DAQP's loop runs while iter < iter_limit, so a solve that reports k
  # iterations needs iter_limit = k + 1 (R/settings.R documents it).
  args <- list(diag(30), rep(1, 30), lower = 0)
  k <- do.call(qp_solve, args)$iterations
  expect_identical(k, 31L)
  at <- function(limit) {
    do.call(qp_solve, c(args, list(settings = qp_settings(iter_limit = limit))))
  }
  for (limit in c(k - 1L, k)) {
    res <- at(limit)
    expect_identical(res$status, "iteration_limit", label = limit)
    expect_identical(res$iterations, limit)
  }
  res <- at(k + 1L)
  expect_identical(res$status, "optimal")
  expect_identical(res$iterations, k)
  # The smallest limit, 1, stops at once.
  expect_identical(at(1L)$status, "iteration_limit")
})

test_that("qp_solve_quadprog() refuses n past 46339 before anything is made dense", {
  # qp_solve_quadprog() checks Amat's dimensions before it transposes Amat,
  # and zqp_prepare() checks them again before converting; reaching the
  # conversion means the checks passed, so a recorder stands in for it.
  skip_if_not_installed("Matrix")
  reached <- function(x, name, call) {
    stop(structure(
      class = c("zuqp_test_converted", "error", "condition"),
      list(message = "converted", call = NULL)
    ))
  }
  local_mocked_bindings(zqp_finite_matrix = reached)
  one_column <- function(n) {
    methods::new(
      "dgTMatrix",
      i = 0L,
      j = 0L,
      x = 1,
      Dim = as.integer(c(n, 1))
    )
  }
  at <- function(n) {
    qp_solve_quadprog(Matrix::Diagonal(n), rep(0, n), one_column(n), 0)
  }
  for (n in c(46338, 46339)) {
    expect_error(
      expect_warning(at(n), class = "zuqp_large_problem"),
      class = "zuqp_test_converted",
      label = n
    )
  }
  expect_error(at(46340), "46339", class = "zuqp_invalid_argument")
})

test_that("qp_solve_quadprog() warns above 5000 variables, not at it", {
  skip_if_not_installed("Matrix")
  local_mocked_bindings(
    zqp_finite_matrix = function(x, name, call) stop("converted")
  )
  at <- function(n) {
    A <- methods::new(
      "dgTMatrix",
      i = 0L,
      j = 0L,
      x = 1,
      Dim = as.integer(c(n, 1))
    )
    qp_solve_quadprog(Matrix::Diagonal(n), rep(0, n), A, 0)
  }
  for (n in c(4999, 5000)) {
    expect_no_warning(expect_error(at(n), "converted"))
  }
  expect_warning(
    expect_error(at(5001), "converted"),
    class = "zuqp_large_problem"
  )
})

test_that("qp_solve_quadprog() limits Amat's entries and the constraints as qp_solve() does", {
  # At the limit and below it the dimensions pass, and bvec's length is
  # what refuses (a bvec of length q would take 8 GB); past it the
  # dimensions are refused first. Amat is sparse, in triplet form, with one
  # entry, so nothing of its size is made.
  skip_if_not_installed("Matrix")
  big <- .Machine$integer.max
  wide <- function(rows, cols) {
    methods::new(
      "dgTMatrix",
      i = 0L,
      j = 0L,
      x = 1,
      Dim = as.integer(c(rows, cols))
    )
  }
  at <- function(n, q) {
    qp_solve_quadprog(diag(n), rep(0, n), wide(n, q), 0)
  }
  # n * q entries, with n = 2.
  for (q in c((big - 3) / 2, (big - 1) / 2)) {
    expect_error(
      at(2, q),
      "`bvec` must have length",
      class = "zuqp_invalid_argument"
    )
  }
  expect_error(
    at(2, (big + 1) / 2),
    "int indices",
    class = "zuqp_invalid_argument"
  )
  # n + q constraints, with n = 1.
  for (q in c(big - 2, big - 1)) {
    expect_error(
      at(1, q),
      "`bvec` must have length",
      class = "zuqp_invalid_argument"
    )
  }
  expect_error(at(1, big), "int indices", class = "zuqp_invalid_argument")
  # The message describes Amat as solve.QP() lays it out.
  expect_error(at(1, big), "`Amat` is 1 by 2147483647")
})

test_that("binary bounds and rows are at most n together, in qp_solve() and qp_model()", {
  # n = 3, three rows: counts of 2, 3 and 4 by every mix of the two
  # arguments, as indices and as logical vectors.
  args <- list(
    H = diag(3),
    f = c(-0.2, -0.7, -0.4),
    A = diag(3) + 0.5,
    bl = c(0, 0, 0),
    bu = c(2, 2, 2),
    lower = 0,
    upper = 1
  )
  counts <- list(
    list(count = 2, binary = 1:2),
    list(count = 2, binary_rows = c(TRUE, FALSE, TRUE)),
    list(count = 3, binary = 1:3),
    list(count = 3, binary = 2, binary_rows = c(1, 3)),
    list(count = 3, binary_rows = 1:3),
    list(count = 4, binary = 1:3, binary_rows = 1),
    list(count = 4, binary = c(TRUE, TRUE, FALSE), binary_rows = 2:3)
  )
  got <- character()
  for (k in counts) {
    a <- c(args, k[setdiff(names(k), "count")])
    for (fun in c("qp_solve", "qp_model")) {
      got <- c(got, outcome_class(do.call(fun, a)))
    }
  }
  # At n the branch and bound runs: every binary on a side.
  res <- do.call(qp_solve, c(args, list(binary = 1:3)))
  expect_identical(
    list(got = got, success = res$success, sides = all(res$x %in% c(0, 1))),
    list(
      got = rep(c("taken", "zuqp_invalid_argument"), c(2 * 5, 2 * 2)),
      success = TRUE,
      sides = TRUE
    )
  )
})

test_that("time_limit stops a branch and bound with its incumbent, feasible", {
  # The knapsack of test-binary.R, optimum 309 in 43 nodes. DAQP reads its
  # timer every 32 nodes (bnb.c), so a limit no solve meets stops it at
  # node 32, by when it has an incumbent: feasible, no success (D18), a
  # point that fits, no better than the optimum.
  w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
  profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
  knap <- function(s) {
    qp_solve(
      NULL,
      -profit,
      A = matrix(w, 1),
      bl = -Inf,
      bu = 165,
      binary = 1:10,
      settings = s
    )
  }
  full <- knap(qp_settings())
  res <- knap(qp_settings(time_limit = 1e-12))
  expect_identical(
    list(
      full = list(full$value, full$nodes > 32L),
      status = res$status,
      success = res$success,
      nodes = res$nodes,
      binary = all(res$x %in% c(0, 1)),
      fits = sum(w * res$x) <= 165,
      value = res$value == -sum(profit * res$x) && res$value >= -309,
      duals = res$duals
    ),
    list(
      full = list(-309, TRUE),
      status = "feasible",
      success = FALSE,
      nodes = 32L,
      binary = TRUE,
      fits = TRUE,
      value = TRUE,
      duals = rep(NA_real_, 11)
    )
  )
})

test_that("time_limit stops a branch and bound without an incumbent, time_limit", {
  # 2 x1 + ... + 2 x9 = 9 has no binary solution, which the tree takes 503
  # nodes to prove; stopped at node 32 it has no point.
  k <- 9
  parity <- function(s) {
    qp_solve(
      diag(k),
      rep(0, k),
      A = matrix(2, 1, k),
      bl = k,
      bu = k,
      binary = 1:k,
      settings = s
    )
  }
  full <- parity(qp_settings())
  res <- parity(qp_settings(time_limit = 1e-12))
  expect_identical(
    list(
      full = list(full$status, full$nodes > 32L),
      status = res$status,
      nodes = res$nodes,
      x = res$x
    ),
    list(
      full = list("infeasible", TRUE),
      status = "time_limit",
      nodes = 32L,
      x = rep(NA_real_, k)
    )
  )
})

test_that("iter_limit bounds each relaxation, not the tree", {
  # D19: a tree whose relaxations each take at most 2 iterations finishes
  # with iter_limit = 3 (k + 1, above), though it takes 11 in all; at 2 the
  # root itself stops.
  withr::local_seed(3)
  n <- 8
  M <- matrix(stats::rnorm(n * n), n)
  H <- crossprod(M) + diag(n)
  f <- 3 * stats::rnorm(n)
  at <- function(limit) {
    qp_solve(
      H,
      f,
      lower = -1,
      upper = 1,
      binary = 1:n,
      settings = qp_settings(iter_limit = limit)
    )
  }
  full <- at(10000)
  res <- at(3)
  root <- at(2)
  expect_identical(
    list(
      full = full$status,
      same = identical(untimed(res), untimed(full)),
      tree = c(res$iterations > 3L, res$nodes > 1L),
      root = list(root$status, root$nodes)
    ),
    list(
      full = "optimal",
      same = TRUE,
      tree = c(TRUE, TRUE),
      root = list("iteration_limit", 1L)
    )
  )
})

test_that("the pruning tolerances trade the optimum for nodes, within themselves", {
  # The knapsack again (optimum -309 in 43 nodes). fval_bound below the
  # optimum prunes every solution; above it keeps the optimum. abs_subopt
  # and rel_subopt stop at an incumbent within them of the optimum, in
  # fewer nodes, and call it optimal.
  w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
  profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
  knap <- function(...) {
    qp_solve(
      NULL,
      -profit,
      A = matrix(w, 1),
      bl = -Inf,
      bu = 165,
      binary = 1:10,
      settings = qp_settings(...)
    )
  }
  bad <- character()
  if (!identical(knap(fval_bound = -310)$status, "infeasible")) {
    bad <- c(bad, "fval_bound below")
  }
  if (!identical(knap(fval_bound = -308)$value, -309)) {
    bad <- c(bad, "fval_bound above")
  }
  for (tol in list(
    list(abs_subopt = 50),
    list(rel_subopt = 0.2),
    list(rel_subopt = 0.05)
  )) {
    res <- do.call(knap, tol)
    loss <- res$value + 309
    allowed <- if (is.null(tol$abs_subopt)) {
      tol$rel_subopt * 309
    } else {
      tol$abs_subopt
    }
    if (
      !identical(res$status, "optimal") ||
        !all(res$x %in% c(0, 1)) ||
        sum(w * res$x) > 165 ||
        loss < 0 ||
        loss > allowed ||
        res$nodes >= 43L
    ) {
      bad <- c(
        bad,
        sprintf(
          "%s: %s, %g in %d nodes",
          toString(tol),
          res$status,
          res$value,
          res$nodes
        )
      )
    }
  }
  expect_identical(bad, character())
})
