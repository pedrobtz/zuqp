# Every constant Stage 2 adds, at limit - 1, limit and limit + 1 (the
# shared correctness rules), on each path that reaches it: the symmetry
# tolerance (design section 8), the finite-bound cap (section 6), the
# large-problem warning and the dimension limits (section 11), and
# iter_limit (section 11).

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
    A <- methods::new("dgTMatrix", i = 0L, j = 0L, x = 1, Dim = as.integer(c(n, 1)))
    qp_solve_quadprog(Matrix::Diagonal(n), rep(0, n), A, 0)
  }
  for (n in c(4999, 5000)) {
    expect_no_warning(expect_error(at(n), "converted"))
  }
  expect_warning(expect_error(at(5001), "converted"), class = "zuqp_large_problem")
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
    expect_error(at(2, q), "`bvec` must have length", class = "zuqp_invalid_argument")
  }
  expect_error(at(2, (big + 1) / 2), "int indices", class = "zuqp_invalid_argument")
  # n + q constraints, with n = 1.
  for (q in c(big - 2, big - 1)) {
    expect_error(at(1, q), "`bvec` must have length", class = "zuqp_invalid_argument")
  }
  expect_error(at(1, big), "int indices", class = "zuqp_invalid_argument")
  # The message describes Amat as solve.QP() lays it out.
  expect_error(at(1, big), "`Amat` is 1 by 2147483647")
})
