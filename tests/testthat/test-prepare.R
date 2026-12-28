# zqp_prepare()'s fast path (zuqp#33, design section 15). Without binaries,
# zqp_prepare() tries zqp_prepare_fast() first: it takes only inputs that
# the checked path, zqp_prepare_checked(), accepts and leaves as they are,
# and returns the identical list; for anything else it returns NULL and
# signals nothing. The oracle is the checked path itself
# (helper-prepare.R), which stays the only source of errors, warnings and
# conversions.

test_that("the fast path returns the checked path's list, or NULL", {
  withr::local_seed(20261228)
  shapes <- if (under_gctorture()) {
    list(c(3, 2))
  } else {
    list(c(1, 0), c(1, 1), c(3, 0), c(3, 2))
  }
  bases <- lapply(shapes, function(s) prepare_base(s[[1]], s[[2]]))
  cases <- prepare_cases(bases, pairs = if (under_gctorture()) 50 else 600)
  verdicts <- vapply(cases, prepare_verdict, "")
  sound <- c(
    "fast",
    "declined, checked refused",
    "declined, checked accepted"
  )
  expect_identical(verdicts[!verdicts %in% sound], character())
  # Not vacuous: the inputs reach each of the three.
  counts <- table(factor(verdicts, sound))
  expect_true(all(counts >= 10), label = paste(counts, collapse = ", "))
})

test_that("plain inputs take the fast path", {
  withr::local_seed(20261229)
  b <- prepare_base(3, 2)
  n <- 3
  plain <- list(
    b,
    utils::modifyList(
      b,
      list(H = `dimnames<-`(b$H, list(letters[1:3], LETTERS[1:3])))
    ),
    utils::modifyList(b, list(f = stats::setNames(b$f, c("x", "y", "z")))),
    utils::modifyList(b, list(f = NULL), keep.null = TRUE),
    utils::modifyList(b, list(H = NULL), keep.null = TRUE),
    utils::modifyList(
      b,
      list(A = NULL, bl = NULL, bu = NULL),
      keep.null = TRUE
    ),
    utils::modifyList(b, list(A = matrix(0, 0, n), bl = NULL, bu = NULL)),
    utils::modifyList(
      b,
      list(lower = NULL, upper = NULL, bl = NULL, bu = NULL),
      keep.null = TRUE
    ),
    utils::modifyList(b, list(lower = -1, upper = 1)),
    utils::modifyList(b, list(lower = -Inf, upper = Inf)),
    utils::modifyList(b, list(lower = b$upper)),
    utils::modifyList(b, list(A = `rownames<-`(b$A, c("r1", "r2")))),
    utils::modifyList(b, list(H = structure(b$H, zuqp_test = 1)))
  )
  for (p in plain) {
    expect_identical(prepare_verdict(p), "fast")
  }

  # And qp_solve(), qp_solve_quadprog() and qp_model() take it: with the
  # checked path made an error, they still solve.
  checked <- function(...) {
    stop(structure(
      class = c("zuqp_test_checked", "error", "condition"),
      list(message = "the checked path", call = NULL)
    ))
  }
  local_mocked_bindings(zqp_prepare_checked = checked)
  res <- qp_solve(b$H, b$f, b$A, b$bl, b$bu, b$lower, b$upper)
  expect_identical(res$status, "optimal")
  expect_equal(
    qp_solve_quadprog(diag(2), c(1, 1), matrix(1, 2, 1), 3)$solution,
    c(1.5, 1.5)
  )
  model <- qp_model(b$H, b$f, b$A, b$bl, b$bu, b$lower, b$upper)
  expect_equal(qp_solve_model(model)$x, res$x)
  # What the fast path declines reaches the checked path: an integer H,
  # and any binary.
  expect_error(
    qp_solve(matrix(c(1L, 0L, 0L, 1L), 2), c(1, 1)),
    class = "zuqp_test_checked"
  )
  expect_error(
    qp_solve(diag(2), c(1, 1), lower = 0, upper = 1, binary = 1),
    class = "zuqp_test_checked"
  )
  expect_error(
    qp_solve(diag(2), c(1, 1), binary_rows = integer()),
    class = "zuqp_test_checked"
  )
})

test_that("a side just inside 1e30 takes the fast path; 1e30 and past it do not", {
  # 1e30 is in [2^99, 2^100), where doubles are 2^47 apart.
  below <- 1e30 - 2^47
  above <- 1e30 + 2^47
  expect_true(below < 1e30 && 1e30 < above)
  expect_true(((below + 1e30) / 2) %in% c(below, 1e30))
  b <- list(
    H = diag(2),
    f = c(1, -1),
    A = matrix(1, 1, 2),
    bl = -Inf,
    bu = Inf,
    lower = -Inf,
    upper = Inf
  )
  for (side in c("lower", "upper", "bl", "bu")) {
    for (sign in c(-1, 1)) {
      p <- b
      p[[side]] <- sign * below
      expect_identical(prepare_verdict(p), "fast")
      out <- zqp_prepare_fast(p$H, p$f, p$A, p$bl, p$bu, p$lower, p$upper)
      expect_identical(out[[side]][[1]], sign * below)
      for (edge in c(1e30, above)) {
        p[[side]] <- sign * edge
        expect_null(zqp_prepare_fast(
          p$H,
          p$f,
          p$A,
          p$bl,
          p$bu,
          p$lower,
          p$upper
        ))
        expect_error(
          zqp_prepare_checked(p$H, p$f, p$A, p$bl, p$bu, p$lower, p$upper),
          class = "zuqp_invalid_argument"
        )
      }
    }
  }
})

test_that("past 5,000 variables the fast path declines, for the warning", {
  f <- rep(1, 5000)
  p <- list(H = NULL, f = f, lower = 0, upper = 1)
  expect_identical(prepare_verdict(p), "fast")
  p$f <- c(f, 1)
  expect_null(zqp_prepare_fast(NULL, p$f, NULL, NULL, NULL, 0, 1))
  expect_warning(
    zqp_prepare_checked(NULL, p$f, NULL, NULL, NULL, 0, 1),
    class = "zuqp_large_problem"
  )
})

test_that("NaN and NA anywhere decline the fast path", {
  b <- list(
    H = diag(2),
    f = c(1, -1),
    A = matrix(1, 1, 2),
    bl = 0,
    bu = 1,
    lower = c(-1, -1),
    upper = c(1, 1)
  )
  for (name in names(b)) {
    for (bad in c(NaN, NA)) {
      p <- b
      p[[name]][[1]] <- bad
      expect_identical(prepare_verdict(p), "declined, checked refused")
      expect_error(
        zqp_prepare_checked(p$H, p$f, p$A, p$bl, p$bu, p$lower, p$upper),
        class = "zuqp_invalid_argument"
      )
    }
  }
  # Off the diagonal of H, where the symmetry test sees it too.
  H <- matrix(c(1, NaN, NaN, 1), 2)
  expect_null(zqp_prepare_fast(H, c(1, 1), NULL, NULL, NULL, NULL, NULL))
})

test_that("-0 keeps its sign through the fast path", {
  is_neg_zero <- function(x) identical(x, 0) && 1 / x < 0
  # 0 and -0 across the diagonal are equal, so H is symmetric to the bit.
  H <- matrix(c(2, -0, 0, 2), 2)
  p <- list(
    H = H,
    f = c(-0, 1),
    A = matrix(c(1, -0), 1),
    bl = -0,
    bu = 1,
    lower = c(-0, -1),
    upper = c(1, -0)
  )
  expect_identical(prepare_verdict(p), "fast")
  out <- zqp_prepare_fast(p$H, p$f, p$A, p$bl, p$bu, p$lower, p$upper)
  expect_true(is_neg_zero(out$H[2, 1]))
  expect_true(is_neg_zero(out$f[[1]]))
  expect_true(is_neg_zero(out$A[1, 2]))
  expect_true(is_neg_zero(out$bl[[1]]))
  expect_true(is_neg_zero(out$lower[[1]]))
  expect_true(is_neg_zero(out$upper[[2]]))
  # -0 to 0 is an equality, as 0 to 0 is.
  p$lower <- c(-0, -1)
  p$upper <- c(0, 1)
  expect_identical(prepare_verdict(p), "fast")
})

test_that("a near-symmetric H declines the fast path, to be symmetrised", {
  H <- matrix(c(1, 2, 2 * (1 + 2^-52), 1), 2)
  expect_null(zqp_prepare_fast(H, c(1, 1), NULL, NULL, NULL, NULL, NULL))
  out <- zqp_prepare_checked(H, c(1, 1), NULL, NULL, NULL, NULL, NULL)
  expect_identical(out$H, (H + t(H)) / 2)
})

test_that("the C predicate is FALSE for what R did not prepare", {
  # src/zqp_pack.c's zqp_fast_values checks types and lengths again, and
  # signals nothing: anything it does not expect is FALSE.
  ok <- list(
    H = diag(2),
    f = c(1, 1),
    A = matrix(1, 1, 2),
    lower = c(-1, -1),
    upper = c(1, 1),
    bl = 0,
    bu = 1
  )
  values <- function(p) {
    .Call(zqp_fast_values, p$H, p$f, p$A, p$lower, p$upper, p$bl, p$bu)
  }
  expect_true(values(ok))
  expect_true(values(utils::modifyList(
    ok,
    list(H = NULL, f = NULL, A = NULL, bl = double(), bu = double()),
    keep.null = TRUE
  )))
  wrong <- list(
    H = list(matrix(c(1L, 0L, 0L, 1L), 2), c(1, 0, 0)),
    f = list(1:2, 1, c(1, 1, 1)),
    A = list(matrix(1L, 1, 2), c(1, 1, 1), 1),
    lower = list(NULL, c(-1L, -1L), -1),
    upper = list(NULL, c(1L, 1L), 1),
    bl = list(NULL, 0L, c(0, 0)),
    bu = list(NULL, 1L, c(1, 1))
  )
  for (name in names(wrong)) {
    for (v in wrong[[name]]) {
      p <- ok
      p[name] <- list(v)
      expect_false(values(p), label = paste(name, deparse(v)))
    }
  }
})
