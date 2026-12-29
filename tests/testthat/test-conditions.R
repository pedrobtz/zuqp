# Conditions (design section 10, D22): the class vector of each, from R and
# from C, against the design's list; and the C guards that stand behind R's
# validation, reached by calling the C entry points with what R never
# passes.

test_that("each error has its class, then zuqp_error, error and condition", {
  cases <- list(
    list(fn = zqp_invalid, class = "zuqp_invalid_argument"),
    list(
      fn = zqp_invalid_model,
      class = c("zuqp_invalid_model", "zuqp_invalid_argument")
    ),
    list(fn = zqp_infeasible, class = "zuqp_infeasible")
  )
  for (case in cases) {
    cnd <- tryCatch(case$fn("a message", call = quote(f(x))), error = identity)
    expect_identical(
      class(cnd),
      c(case$class, "zuqp_error", "error", "condition")
    )
    expect_identical(conditionMessage(cnd), "a message")
    expect_identical(conditionCall(cnd), quote(f(x)))
  }
})

test_that("warnings are zuqp_warning, never zuqp_error", {
  w <- tryCatch(
    zqp_warn("zuqp_large_problem", "a message", call = quote(f(x))),
    warning = identity
  )
  expect_identical(
    class(w),
    c("zuqp_large_problem", "zuqp_warning", "warning", "condition")
  )
  expect_false(inherits(w, "zuqp_error"))
  expect_false(inherits(w, "error"))
})

test_that("errors raised in C have the same classes as R's", {
  # zuqp_setup_error from a real setup (test-status.R has the solve); and
  # zuqp_internal_error from a C guard.
  cnd <- tryCatch(
    qp_solve(
      diag(c(1, 0)),
      c(1, 1),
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
  expect_null(conditionCall(cnd))
  cnd <- tryCatch(
    .Call(zqp_settings_roundtrip, list()),
    error = identity
  )
  expect_identical(
    class(cnd),
    c("zuqp_internal_error", "zuqp_error", "error", "condition")
  )
  expect_match(conditionMessage(cnd), "primal_tol", fixed = TRUE)
})

test_that("C refuses settings R would never pass", {
  s <- unclass(qp_settings())
  bad <- list(
    "not a list" = 1,
    "no fields" = list(),
    "unnamed" = unname(s),
    "a field missing" = s[-7],
    "an integer where C reads a double" = replace(s, "primal_tol", list(1L)),
    "a double where C reads an int" = replace(s, "iter_limit", list(10)),
    "a field of length 2" = replace(s, "dual_tol", list(c(1, 2))),
    "a field of length 0" = replace(s, "presolve", list(integer()))
  )
  for (what in names(bad)) {
    expect_error(
      .Call(zqp_settings_roundtrip, bad[[what]]),
      class = "zuqp_internal_error",
      label = what
    )
  }
  # The settings as R passes them are taken; zuqp's own polish is not
  # DAQP's, so it does not come back.
  expect_identical(
    .Call(zqp_settings_roundtrip, s),
    s[setdiff(names(s), "polish")]
  )
})

test_that("C refuses problems R would never pass", {
  s <- qp_settings()
  pack <- function(
    H = diag(2),
    f = c(1, 1),
    A = matrix(1, 1, 2),
    bl = -1,
    bu = 1,
    lower = c(0, 0),
    upper = c(1, 1),
    binary = NULL,
    settings = s
  ) {
    .Call(zqp_test_pack, H, f, A, bl, bu, lower, upper, binary, settings)
  }
  expect_identical(pack()$m, 3L)
  # The binaries and polish as R passes them are taken.
  v <- pack(
    binary = c(TRUE, FALSE, TRUE),
    settings = qp_settings(polish = TRUE)
  )
  expect_identical(v$sense, c(16L, 0L, 16L))
  expect_true(v$has_binary)
  expect_true(v$polish)
  bad <- list(
    "integer lower" = list(lower = c(0L, 0L)),
    "no variables" = list(
      H = NULL,
      f = double(),
      A = NULL,
      lower = double(),
      upper = double()
    ),
    "upper of the wrong length" = list(upper = c(1, 1, 1)),
    "integer upper" = list(upper = c(1L, 1L)),
    "integer A" = list(A = matrix(1L, 1, 2)),
    "A without dimensions" = list(A = c(1, 1)),
    "A with the wrong columns" = list(A = matrix(1, 1, 3)),
    "A as a 3-d array" = list(A = array(1, c(1, 2, 1))),
    "bl of the wrong length" = list(bl = c(-1, -1)),
    "bu missing" = list(bu = NULL),
    "H of the wrong length" = list(H = diag(3)),
    "integer H" = list(H = matrix(c(1L, 0L, 0L, 1L), 2)),
    "f of the wrong length" = list(f = 1),
    "integer f" = list(f = c(1L, 1L)),
    "binary of the wrong length" = list(binary = c(TRUE, FALSE)),
    "binary not logical" = list(binary = c(1L, 0L, 0L)),
    "binary with NA" = list(binary = c(TRUE, NA, FALSE)),
    "a binary with an infinite side" = list(
      binary = c(TRUE, FALSE, FALSE),
      upper = c(Inf, 1)
    ),
    "a binary row with an infinite side" = list(
      binary = c(FALSE, FALSE, TRUE),
      bl = -Inf
    ),
    "more binaries than variables" = list(binary = c(TRUE, TRUE, TRUE)),
    "polish missing" = list(settings = unclass(s)[-20]),
    "polish NA" = list(settings = replace(unclass(s), "polish", list(NA))),
    "polish a number" = list(settings = replace(unclass(s), "polish", list(1L)))
  )
  for (what in names(bad)) {
    expect_error(
      do.call(pack, bad[[what]]),
      class = "zuqp_internal_error",
      label = what
    )
  }
})

test_that("C refuses n past 46339 itself, whatever R checked", {
  # The guard R's zqp_check_dims() stands in front of (test-limits.R).
  n <- 46340
  expect_error(
    .Call(
      zqp_test_pack,
      NULL,
      rep(1, n),
      NULL,
      NULL,
      NULL,
      rep(0, n),
      rep(1, n),
      NULL,
      qp_settings()
    ),
    class = "zuqp_internal_error"
  )
  n <- 46339
  v <- .Call(
    zqp_test_pack,
    NULL,
    rep(1, n),
    NULL,
    NULL,
    NULL,
    rep(0, n),
    rep(1, n),
    NULL,
    qp_settings()
  )
  expect_identical(v$n, 46339L)
})

test_that("C refuses A's entries and the constraints past INT_MAX itself", {
  # zuqp#75: the guard R's zqp_check_dims() stands in front of
  # (test-limits.R), straddled in C through compact sequences with a dim
  # attribute, so nothing of size r * n is made. A dimension the guard
  # passes reaches the next check, of bl's length (bl is given as one
  # number), so the message names which check refused it. INT_MAX is
  # prime: r * n reaches it only at n = 1, where n + r is past it.
  big <- .Machine$integer.max
  refusal <- function(n, r) {
    A <- as.double(seq_len(r * n))
    dim(A) <- c(r, n)
    err <- tryCatch(
      .Call(
        zqp_test_pack,
        NULL,
        rep(1, n),
        A,
        0,
        0,
        rep(0, n),
        rep(1, n),
        NULL,
        qp_settings()
      ),
      zuqp_internal_error = identity
    )
    msg <- conditionMessage(err)
    c(dims = grepl("int can index", msg), bl = grepl("bl is not", msg))
  }
  expect_identical(
    list(
      entries_below = refusal(2, (big - 1) / 2),
      entries_above = refusal(2, (big + 1) / 2),
      rows_below = refusal(1, big - 1),
      rows_at = refusal(1, big)
    ),
    list(
      entries_below = c(dims = FALSE, bl = TRUE),
      entries_above = c(dims = TRUE, bl = FALSE),
      rows_below = c(dims = FALSE, bl = TRUE),
      rows_at = c(dims = TRUE, bl = FALSE)
    )
  )
})

test_that("the solve entry point refuses what R would never pass, before DAQP", {
  expect_error(
    .Call(
      zqp_solve,
      diag(2),
      c(1, 1),
      NULL,
      NULL,
      NULL,
      c(0L, 0L),
      c(1, 1),
      NULL,
      qp_settings(),
      FALSE
    ),
    class = "zuqp_internal_error"
  )
})

test_that("a workspace DAQP could not allocate is a zuqp_alloc_error, on every path", {
  # zuqp#38: DAQP checks none of its allocations, and without work->v it
  # solved with f taken as 0, (0, 0) here, and called that optimal. zuqp
  # checks the workspace after each setup. The test hook frees v after the
  # k-th setup, as a failed allocation leaves it; each path must raise
  # zuqp_alloc_error, and the next call, with nothing failed, must solve
  # min 1/2 |x|^2 - x1 - x2 over x1 + x2 <= 1 to (1/2, 1/2), or what the
  # model holds. A branch and bound's re-solve is the second setup of its
  # solve, and the leaf one flip away (zuqp#40) a later one. A model whose
  # setup failed is not ready, so its next update or
  # solve sets it up again. Collected and asserted once, for gctorture.
  withr::defer(drop_v(0L))
  p <- qp_problem(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = -Inf, bu = 1)
  p$lower <- c(0, 0)
  p$upper <- c(2, 2)
  class_of <- function(expr) {
    cnd <- tryCatch(expr, error = identity)
    if (inherits(cnd, "condition")) class(cnd) else "no error"
  }
  right <- function(res, x = c(0.5, 0.5)) {
    isTRUE(res$success) && max(abs(res$x - x)) <= 1e-6 * max(1, abs(x))
  }
  alloc <- c("zuqp_alloc_error", "zuqp_error", "error", "condition")
  out <- list()
  drop_v(1L)
  out$qp_solve <- class_of(cold_of(p))
  out$qp_solve_after <- right(cold_of(p))
  drop_v(1L)
  out$quadprog <- class_of(
    qp_solve_quadprog(diag(2), c(1, 1), matrix(-1, 2, 1), -1)
  )
  # Klee-Minty with x1 binary and a singular H: its branch and bound ends
  # on the proximal path, so its incumbent's leaf is re-solved.
  km <- km_binary(diag(c(0, 1, 0)))
  out$resolved <- !is.na(attr(solve_raw(km), "daqp")$resolve_code)
  drop_v(2L)
  out$resolve <- class_of(solve_binary(km))
  out$resolve_after <- right(solve_binary(km), c(0, 0, 125))
  # zuqp#40: the leaf one flip away from a made-up incumbent's is the
  # second setup (test-binary-flips.R), a QP's in a workspace of its own
  # and an LP's by a one-shot solve. Made up, so that DAQP's own tree,
  # whose incumbent differs by platform, does not decide whether it runs.
  made <- function(lp) {
    q <- qp_problem(
      if (lp) NULL else diag(3),
      c(0.3, 0.2, -1),
      lower = c(0, 0, -5),
      upper = c(1, 1, 5)
    )
    q$binary <- 1:2
    made_up_result(q, 1L, x = c(1, 0, if (lp) 5 else 1), n_prox = 1L)
  }
  drop_v(2L)
  out$neighbour_made <- class_of(made(FALSE))
  drop_v(2L)
  out$neighbour_lp <- class_of(made(TRUE))
  out$neighbour_lp_after <- right(made(TRUE), c(0, 0, 5))
  drop_v(1L)
  out$qp_model <- class_of(model_of(p))
  # 0 x >= 1: DAQP's setup calls it infeasible, and the model is not ready
  # until an update makes it consistent.
  m <- model_of(updated(p, list(A = matrix(0, 1, 2), bl = 1, bu = 3)))
  drop_v(1L)
  out$qp_update <- class_of(
    qp_update(m, A = matrix(1, 1, 2), bl = -Inf, bu = 1)
  )
  drop_v(1L)
  out$qp_solve_model <- class_of(qp_solve_model(m))
  out$qp_solve_model_after <- right(qp_solve_model(m))
  expect_identical(
    out,
    list(
      qp_solve = alloc,
      qp_solve_after = TRUE,
      quadprog = alloc,
      resolved = TRUE,
      resolve = alloc,
      resolve_after = TRUE,
      neighbour_made = alloc,
      neighbour_lp = alloc,
      neighbour_lp_after = TRUE,
      qp_model = alloc,
      qp_update = alloc,
      qp_solve_model = alloc,
      qp_solve_model_after = TRUE
    )
  )
})
