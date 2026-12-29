# Semidefinite problems and LPs (design sections 6 and 8, D19 and D20). The
# oracles are zuactglm's brute-force inner-problem oracle (helper-
# semidefinite.R), LPs with published optima and their vertices enumerated,
# QPs built from their KKT conditions with a known optimum, and KKT points
# worked out by hand for the polish's made-up outcomes. Each loop collects
# what differs and asserts once, which keeps the file cheap under gctorture.

test_that("the inner problems in the split form match zuactglm's oracle, with polish", {
  # zuactglm's settings (design section 8): coefficients to 1e-9 and the
  # zero, lower-bound and upper-bound patterns exactly, at three scales of
  # the problem, whose solution the scale leaves as it is. With the box as
  # rows beside p, q >= 0, polish solves the rows' working set too; the
  # rows' values are not snapped (D20), so there the coefficients are to
  # 1e-9 and the patterns are not asserted. And why polish exists: without
  # it, at scale 1e-3, some case misses 1e-9, as DAQP's proximal stop test
  # is absolute: at eta_prox = 1e-6, DAQP's automatic value, set here since
  # zuqp's eta relative to small costs (zuqp#42) leaves the worst at 1.1e-9,
  # too near 1e-9 to assert either way. The oracle runs once per case for
  # all three.
  s <- qp_settings(primal_tol = 1e-12, polish = TRUE)
  bad <- character()
  unpolished <- numeric()
  cases <- inner_cases()
  for (i in seq_along(cases)) {
    case <- cases[[i]]
    ora <- inner_oracle(case$H, case$g, case$la, case$ri, case$lo, case$hi)
    for (scale in c(1e-3, 1, 1e3)) {
      res <- solve_raw(inner_split(case, scale), s)
      d <- inner_diff(inner_beta(res$x), case, ora)
      if (!isTRUE(res$success)) {
        d <- c(d, res$status)
      }
      if (!attr(res, "daqp")$polished) {
        d <- c(d, "not polished")
      }
      if (length(d)) {
        bad <- c(bad, sprintf("case %d at %g: %s", i, scale, toString(d)))
      }
    }
    for (scale in c(1e-3, 1e3)) {
      p <- inner_split(case, scale, rows = TRUE)
      res <- qp_solve(
        p$H,
        p$f,
        A = p$A,
        bl = p$bl,
        bu = p$bu,
        lower = p$lower,
        settings = s
      )
      err <- rel_err(inner_beta(res$x), ora$beta)
      if (!isTRUE(res$success) || err > 1e-9) {
        bad <- c(
          bad,
          sprintf("rows, case %d at %g: %s, %g", i, scale, res$status, err)
        )
      }
    }
    p <- inner_split(case, 1e-3)
    res <- qp_solve(
      p$H,
      p$f,
      lower = p$lower,
      upper = p$upper,
      settings = qp_settings(primal_tol = 1e-12, eta_prox = 1e-6)
    )
    unpolished[[i]] <- rel_err(inner_beta(res$x), ora$beta)
  }
  expect_identical(
    list(bad = bad, unpolished_misses = max(unpolished) > 1e-9),
    list(bad = character(), unpolished_misses = TRUE)
  )
})

test_that("without polish x is exactly on its active bounds", {
  # The snap (D20) on the proximal path: every bound in the final working
  # set holds exactly, though DAQP's own x misses some of them.
  cases <- inner_cases()
  bad <- character()
  missed <- 0
  for (i in seq_along(cases)) {
    p <- inner_split(cases[[i]])
    res <- solve_raw(p, qp_settings(primal_tol = 1e-12))
    raw <- attr(res, "daqp")
    n <- length(res$x)
    act <- which(res$active[seq_len(n)])
    side <- ifelse(raw$lower[act], p$lower[act], p$upper[act])
    if (!isTRUE(res$success) || !identical(unname(res$x[act]), side)) {
      bad <- c(bad, sprintf("case %d", i))
    }
    missed <- missed + sum(raw$x[act] != side)
  }
  expect_identical(
    list(bad = bad, daqp_missed = missed > 0),
    list(bad = character(), daqp_missed = TRUE)
  )
})

test_that("a semidefinite QP reaches its known optimum, with and without polish", {
  # psd_known_qp(): KKT holds at x0 by construction, so its value is the
  # optimum; x need not be x0, as H is singular. The solution's own KKT
  # residuals are checked too, and regularised is TRUE (D19).
  withr::local_seed(5)
  bad <- character()
  for (j in 1:6) {
    p <- psd_known_qp(n = 6, rank = 3, r = 3, n_active = 3)
    for (polish in c(FALSE, TRUE)) {
      res <- qp_solve(
        p$H,
        p$f,
        A = p$A,
        bl = p$bl,
        bu = p$bu,
        lower = p$lower,
        upper = p$upper,
        settings = qp_settings(polish = polish)
      )
      if (
        !isTRUE(res$success) ||
          !isTRUE(res$regularised) ||
          rel_err(res$value, p$value) > 1e-8 ||
          length(kkt_diff(p, res))
      ) {
        bad <- c(
          bad,
          sprintf(
            "problem %d, polish %s: %s, value %.12g of %.12g",
            j,
            polish,
            res$status,
            res$value,
            p$value
          )
        )
      }
    }
  }
  expect_identical(bad, character())
})

test_that("LPs reach their published optima", {
  # Each a maximum, solved as the minimum of -c'x: Hillier and Lieberman's
  # Wyndor Glass, x = (2, 6) and 36; Chvatal's (Linear Programming, ch. 2)
  # first example, x = (2, 0, 1) and 13; Klee and Minty's cube for n = 3,
  # x = (0, 0, 125) and 125; and a minimum by hand, x1 + x2 s.t.
  # x1 + 2 x2 >= 4, 3 x1 + x2 >= 6, at their crossing (8/5, 6/5), 14/5.
  # Polish, with no H, solves each vertex's working set too. DAQP's vertex is
  # already exact to rounding, so which of the two points is kept turns on
  # the last bit, which differs between platforms; either is the optimum.
  lps <- list(
    list(
      p = qp_problem(
        NULL,
        -c(3, 5),
        A = rbind(c(1, 0), c(0, 2), c(3, 2)),
        bu = c(4, 12, 18),
        bl = -Inf,
        lower = 0
      ),
      x = c(2, 6),
      value = -36
    ),
    list(
      p = qp_problem(
        NULL,
        -c(5, 4, 3),
        A = rbind(c(2, 3, 1), c(4, 1, 2), c(3, 4, 2)),
        bl = -Inf,
        bu = c(5, 11, 8),
        lower = 0
      ),
      x = c(2, 0, 1),
      value = -13
    ),
    list(
      p = qp_problem(
        NULL,
        -c(4, 2, 1),
        A = rbind(c(1, 0, 0), c(4, 1, 0), c(8, 4, 1)),
        bl = -Inf,
        bu = c(5, 25, 125),
        lower = 0
      ),
      x = c(0, 0, 125),
      value = -125
    ),
    list(
      p = qp_problem(
        NULL,
        c(1, 1),
        A = rbind(c(1, 2), c(3, 1)),
        bl = c(4, 6),
        bu = Inf,
        lower = 0
      ),
      x = c(8, 6) / 5,
      value = 14 / 5
    )
  )
  bad <- character()
  for (i in seq_along(lps)) {
    lp <- lps[[i]]
    res <- cold_of(lp$p)
    # The vertex enumeration agrees with the published optimum.
    vert <- lp_vertex_optimum(lp$p)
    pol <- solve_raw(lp$p, qp_settings(polish = TRUE))
    d <- c(
      if (!identical(res$status, "optimal")) res$status,
      kkt_diff(lp$p, res),
      if (!isTRUE(res$regularised)) "not regularised",
      if (rel_err(res$x, lp$x) > 1e-9) "x",
      if (rel_err(res$value, lp$value) > 1e-9) "value",
      if (rel_err(vert$x, lp$x) > 1e-9) "vertices",
      if (!identical(pol$status, "optimal")) paste("polish", pol$status),
      kkt_diff(lp$p, pol),
      if (rel_err(pol$x, lp$x) > 1e-9) "polished x"
    )
    if (length(d)) bad <- c(bad, sprintf("LP %d: %s", i, toString(d)))
  }
  # A made-up outcome of DAQP's a little off Wyndor Glass's vertex, with the
  # right working set (rows 2 and 3 at their upper sides, multipliers 1.5
  # and 1 by hand), has one answer: polish's, the vertex.
  made <- made_up_result(
    lps[[1]]$p,
    1L,
    x = c(2, 6) + 1e-7,
    lam = c(0, 0, 0, 1.5 + 1e-7, 1 + 1e-7),
    active = c(FALSE, FALSE, FALSE, TRUE, TRUE),
    lower = rep(FALSE, 5),
    n_prox = 2L,
    settings = qp_settings(polish = TRUE)
  )
  expect_identical(
    list(
      bad = bad,
      polished = attr(made, "daqp")$polished,
      vertex = rel_err(made$x, c(2, 6)) <= 1e-12,
      duals = rel_err(made$duals, c(0, 0, 0, 1.5, 1)) <= 1e-12
    ),
    list(bad = character(), polished = TRUE, vertex = TRUE, duals = TRUE)
  )
})

test_that("random bounded LPs reach their best vertex", {
  # Boxes with two-sided rows about a feasible point: bounded and feasible,
  # their optimum a vertex, found by enumeration (lp_vertex_optimum()).
  withr::local_seed(17)
  bad <- character()
  for (j in 1:8) {
    n <- 3
    x0 <- stats::runif(n, -1, 1)
    A <- matrix(stats::rnorm(2 * n), 2)
    at <- as.vector(A %*% x0)
    p <- qp_problem(
      NULL,
      stats::rnorm(n),
      A = A,
      bl = at - stats::runif(2, 0.1, 1),
      bu = at + stats::runif(2, 0.1, 1),
      lower = -2,
      upper = 2
    )
    vert <- lp_vertex_optimum(p)
    res <- cold_of(p)
    d <- c(
      if (!isTRUE(res$success)) res$status,
      kkt_diff(p, res),
      if (rel_err(res$value, vert$value) > 1e-9) "value",
      if (rel_err(res$x, vert$x) > 1e-7) "x"
    )
    if (length(d)) bad <- c(bad, sprintf("LP %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("an unbounded LP is unbounded, with no point", {
  # min -x1 s.t. x1 - x2 <= 1, x >= 0: x = (t + 1, t) for every t >= 0.
  # Bounded by a box, the same LP has its optimum at the box's corner.
  lp <- function(...) {
    qp_solve(
      NULL,
      c(-1, 0),
      A = matrix(c(1, -1), 1),
      bl = -Inf,
      bu = 1,
      lower = 0,
      ...
    )
  }
  res <- lp()
  m <- qp_model(
    NULL,
    c(-1, 0),
    A = matrix(c(1, -1), 1),
    bl = -Inf,
    bu = 1,
    lower = 0
  )
  boxed <- lp(upper = 5)
  expect_identical(
    list(
      status = res$status,
      success = res$success,
      x = res$x,
      regularised = res$regularised,
      model = qp_solve_model(m)$status,
      boxed = boxed$status,
      corner = boxed$x[[1]]
    ),
    list(
      status = "unbounded",
      success = FALSE,
      x = c(NA_real_, NA_real_),
      regularised = TRUE,
      model = "unbounded",
      boxed = "optimal",
      corner = 5
    )
  )
})

test_that("a fixed variable that H does not curve is solved, on every path", {
  # zuqp#56: min 1/2 x2^2 - 0.3 x1 with x1 fixed at 1 and x2 in [-3, 3]:
  # (1, 0), value -0.3. DAQP v0.12.1 returned unbounded for the fixed,
  # uncurved x1 pushed off its side by its cost, one-shot, in a model and
  # through the quadprog front end; an equality row in its place was
  # solved. quadprog's form: x1 = 1 as an equality, x2 >= -3 and -x2 >= -3.
  H <- diag(c(0, 1))
  f <- c(-0.3, 0)
  solved <- function(r) {
    list(r$status, r$success, round(r$x, 9), round(r$value, 9))
  }
  want <- list("optimal", TRUE, c(1, 0), -0.3)
  fe <- qp_solve_quadprog(
    H,
    -f,
    cbind(c(1, 0), c(0, 1), c(0, -1)),
    c(1, -3, -3),
    meq = 1
  )
  expect_identical(
    list(
      one_shot = solved(qp_solve(H, f, lower = c(1, -3), upper = c(1, 3))),
      model = solved(qp_solve_model(
        qp_model(H, f, lower = c(1, -3), upper = c(1, 3))
      )),
      quadprog = list(round(fe$solution, 9), round(fe$value, 9)),
      row = solved(qp_solve(
        H,
        f,
        A = matrix(c(1, 0), 1),
        bl = 1,
        bu = 1,
        lower = c(-Inf, -3),
        upper = c(Inf, 3)
      ))
    ),
    list(
      one_shot = want,
      model = want,
      quadprog = list(c(1, 0), -0.3),
      row = want
    )
  )
})

test_that("a boxed semidefinite QP is never unbounded", {
  # zuqp#56, zuqp#61: every variable has two finite bounds, so there is an
  # optimum, here the minimiser over the box of a separable objective: a
  # variable without curvature at the side its cost points to (either side
  # for no cost), a curved one clamped. Some variables are fixed. The
  # cost scales are those of the review's sweep, below 1 and below 0.01,
  # and most curved variables have no cost.
  withr::local_seed(56)
  bad <- character()
  for (k in 1:200) {
    n <- 3
    h <- c(0, stats::runif(n - 1) * (stats::runif(n - 1) < 0.7))
    f <- stats::runif(n, -1, 1) * c(1, 0.01)[(k %% 2) + 1]
    # DAQP's unbounded came with no cost where H curves.
    f[h > 0 & stats::runif(n) < 0.7] <- 0
    lo <- round(stats::runif(n, -2, 0), 1)
    up <- pmax(lo, round(stats::runif(n, -1, 2), 1))
    fixed <- stats::runif(n) < 0.3
    up[fixed] <- lo[fixed]
    x <- ifelse(
      h > 0,
      pmin(pmax(-f / pmax(h, 1e-300), lo), up),
      ifelse(f > 0, lo, up)
    )
    value <- sum(0.5 * h * x^2 + f * x)
    r <- qp_solve(diag(h), f, lower = lo, upper = up)
    if (
      !isTRUE(r$success) ||
        abs(r$value - value) > 1e-9 * max(1, abs(value))
    ) {
      bad <- c(
        bad,
        sprintf("%d: %s, value %.17g, not %.17g", k, r$status, r$value, value)
      )
    }
  }
  expect_identical(bad, character())
})

test_that("an LP model after updates of f and the sides is the cold solve", {
  # Warm equals cold (design section 7) on the proximal path, each warm
  # solution checked against its own KKT residuals.
  withr::local_seed(23)
  p <- qp_problem(
    NULL,
    c(1, -2, 0.5),
    A = rbind(c(1, 1, 1), c(1, -1, 0)),
    bl = c(-1, -1),
    bu = c(2, 1),
    lower = -2,
    upper = 2
  )
  m <- model_of(p)
  bad <- character()
  for (j in 1:5) {
    changes <- if (j %% 2) {
      list(f = stats::rnorm(3))
    } else {
      list(bl = c(-1, -1) - stats::runif(2), bu = c(2, 1) + stats::runif(2))
    }
    update_with(m, changes)
    p <- updated(p, changes)
    d <- warm_cold_diff(p, qp_solve_model(m), cold_of(p))
    if (length(d)) bad <- c(bad, sprintf("update %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("eps_prox has its three meanings", {
  # Design section 5: negative is automatic (only a singular H is
  # regularised), positive forces the proximal iterations, 0 turns them
  # off. An LP is always solved by them (setup marks every direction).
  pd <- qp_problem(diag(c(2, 1)), c(-2, -1), lower = -5, upper = c(5, 0.5))
  singular <- qp_problem(diag(c(2, 0)), c(-2, 1), lower = 0, upper = 3)
  lp <- qp_problem(NULL, c(-2, 1), lower = 0, upper = 3)
  run <- function(p, eps) {
    qp_solve(
      p$H,
      p$f,
      lower = p$lower,
      upper = p$upper,
      settings = qp_settings(eps_prox = eps)
    )
  }
  out <- list()
  for (eps in c(-1e-6, 1e-3, 0)) {
    a <- run(pd, eps)
    out[[sprintf("pd %g", eps)]] <- c(a$regularised, a$x)
    b <- run(lp, eps)
    out[[sprintf("lp %g", eps)]] <- c(b$regularised, b$x)
    if (eps != 0) {
      d <- run(singular, eps)
      out[[sprintf("singular %g", eps)]] <- c(d$regularised, d$x)
    }
  }
  # By hand: the positive definite problem's x = (1, 0.5), the bound on x2
  # active; the singular one's x = (1, 0); the LP's (3, 0). To 1e-6: a
  # forced eps_prox stops on DAQP's absolute test, 2.5e-7 off for the
  # singular one here, which polish is for (D20).
  expect_equal(
    out,
    list(
      "pd -1e-06" = c(0, 1, 0.5),
      "lp -1e-06" = c(1, 3, 0),
      "singular -1e-06" = c(1, 1, 0),
      "pd 0.001" = c(1, 1, 0.5),
      "lp 0.001" = c(1, 3, 0),
      "singular 0.001" = c(1, 1, 0),
      "pd 0" = c(0, 1, 0.5),
      "lp 0" = c(1, 3, 0)
    ),
    tolerance = 1e-6
  )
  # And 0 with a singular H is DAQP's nonconvex, raised at setup (§8).
  err <- stop_of(run(singular, 0))
  expect_identical(
    list(
      class = class(err)[[1]],
      nonconvex = grepl("nonconvex", conditionMessage(err), fixed = TRUE)
    ),
    list(class = "zuqp_setup_error", nonconvex = TRUE)
  )
})

test_that("polish re-solves the working set and keeps only what is better", {
  # min x1^2 - 2 x1 + x2 s.t. 0 <= x <= 3, with H = diag(2, 0) singular:
  # by hand x = (1, 0), the lower bound on x2 active with dual -1. A made-up
  # outcome of DAQP's (src/zqp_result.c) a little off that point, with the
  # right working set.
  p <- qp_problem(diag(c(2, 0)), c(-2, 1), lower = 0, upper = 3)
  off <- function(settings, ...) {
    made_up_result(
      p,
      1L,
      x = c(1 + 1e-7, 3e-12),
      lam = c(0, -1 + 1e-7),
      active = c(FALSE, TRUE),
      lower = c(FALSE, TRUE),
      n_prox = 2L,
      settings = settings,
      ...
    )
  }
  # Without polish only the snap applies: the bound, not x1.
  view <- function(res) {
    list(polished = attr(res, "daqp")$polished, x = res$x, duals = res$duals)
  }
  expect_identical(
    list(
      polish = view(off(qp_settings(polish = TRUE))),
      none = view(off(qp_settings()))
    ),
    list(
      polish = list(polished = TRUE, x = c(1, 0), duals = c(0, -1)),
      none = list(polished = FALSE, x = c(1 + 1e-7, 0), duals = c(0, -1 + 1e-7))
    )
  )
})

test_that("polish is refused when its point is not a solution", {
  # One made-up outcome per check polish makes (src/zqp_polish.c), each
  # refused by that check alone; each time DAQP's point is kept, snapped,
  # and its duals. All have H = diag(2, 0) and f = (-2, 1), but the last.
  H <- diag(c(2, 0))
  f <- c(-2, 1)
  cases <- list(
    # The upper bound on x2 claimed: its dual comes out -1, the wrong sign.
    "a multiplier of the wrong sign" = list(
      p = qp_problem(H, f, lower = c(0, 0), upper = c(1.2, 3)),
      x = c(1.2, 0.3),
      lam = c(0, 0.5),
      active = c(FALSE, TRUE),
      lower = c(FALSE, FALSE),
      want = c(1.2, 3)
    ),
    # The right working set for x2, but the polished x1 = 1 breaks
    # x1 <= 0.8, which DAQP's point meets.
    "a constraint outside it broken" = list(
      p = qp_problem(H, f, lower = c(0, 0), upper = c(0.8, 3)),
      x = c(0.8, 0),
      lam = c(0, -1),
      active = c(FALSE, TRUE),
      lower = c(FALSE, TRUE),
      want = c(0.8, 0)
    ),
    # The row's lower side claimed, which is -Inf: polish would put x2 at
    # -1e30, which no other check sees, as nothing else bounds it.
    "an infinite side" = list(
      p = qp_problem(H, f, A = matrix(1, 1, 2), bl = -Inf, bu = 1.5),
      x = c(1.5, -2),
      lam = c(0, 0, -1),
      active = c(FALSE, FALSE, TRUE),
      lower = c(FALSE, FALSE, TRUE),
      want = c(1.5, -2)
    ),
    # A working set whose system has no solution, H = [1 1; 1 1] with f =
    # (-1, 1): the step polish takes leaves a larger residual than DAQP's.
    "a larger KKT residual" = list(
      p = qp_problem(matrix(1, 2, 2), c(-1, 1)),
      x = c(0, 0),
      lam = c(0, 0),
      active = c(FALSE, FALSE),
      lower = c(FALSE, FALSE),
      want = c(0, 0)
    )
  )
  s <- qp_settings(polish = TRUE)
  bad <- character()
  for (what in names(cases)) {
    k <- cases[[what]]
    res <- made_up_result(
      k$p,
      1L,
      x = k$x,
      lam = k$lam,
      active = k$active,
      lower = k$lower,
      settings = s
    )
    if (
      attr(res, "daqp")$polished ||
        !identical(res$x, k$want) ||
        !identical(res$duals, k$lam)
    ) {
      bad <- c(bad, what)
    }
  }
  expect_identical(bad, character())
})

test_that("polish is not tried without a success or after branch and bound", {
  # optimal_inexact without binaries is no success (D18); with binaries the
  # working set is not the incumbent's (D20). x stays as DAQP left it.
  p <- qp_problem(diag(c(2, 0)), c(-2, 1), lower = 0, upper = 3)
  s <- qp_settings(polish = TRUE)
  x <- c(1 + 1e-7, 3e-12)
  args <- list(
    x = x,
    lam = c(0, -1),
    active = c(FALSE, TRUE),
    lower = c(FALSE, TRUE),
    settings = s
  )
  inexact <- do.call(made_up_result, c(list(p, 4L), args))
  p$binary <- 2L
  binary <- do.call(made_up_result, c(list(p, 1L), args))
  expect_identical(
    list(
      inexact = list(attr(inexact, "daqp")$polished, inexact$x),
      binary = list(attr(binary, "daqp")$polished, binary$x)
    ),
    list(
      inexact = list(FALSE, c(1 + 1e-7, 0)),
      binary = list(FALSE, c(1 + 1e-7, 0))
    )
  )
})

test_that("polish's sign and rank tolerances hold at their limits", {
  # src/zqp_polish.c: a multiplier is on the wrong side's sign past 1e-9
  # times the gradient's scale (2 here, from H x and f), and a pivot below
  # 1e-12 of the largest is none. Each at the limit, just inside and just
  # past it.
  sign_case <- function(k) {
    # x2 >= 0 active with dual 2e-9 k, positive, the wrong sign for a lower
    # side once it passes the tolerance 2e-9.
    p <- qp_problem(
      diag(c(2, 0)),
      c(-2, -2e-9 * k),
      lower = c(-5, 0),
      upper = c(5, 3)
    )
    res <- made_up_result(
      p,
      1L,
      x = c(1 + 1e-7, 0),
      lam = c(0, 2e-9 * k),
      active = c(FALSE, TRUE),
      lower = c(FALSE, TRUE),
      settings = qp_settings(polish = TRUE)
    )
    attr(res, "daqp")$polished
  }
  rank_case <- function(d) {
    # H = diag(1, d): with d a pivot, x2 moves to its optimum 0.5; without,
    # it stays where DAQP put it, 0.3.
    p <- qp_problem(diag(c(1, d)), c(-1, -0.5 * d))
    res <- made_up_result(
      p,
      1L,
      x = c(1 + 1e-7, 0.3),
      settings = qp_settings(polish = TRUE)
    )
    round(res$x[[2]], 9)
  }
  expect_identical(
    list(
      sign = vapply(c(1 - 1e-6, 1, 1 + 1e-6), sign_case, TRUE),
      rank = vapply(1e-12 * c(1 + 1e-6, 1, 1 - 1e-6), rank_case, 0)
    ),
    list(sign = c(TRUE, TRUE, FALSE), rank = c(0.5, 0.3, 0.3))
  )
})

test_that("polish's sign test is relative to the gradient's terms, unfloored", {
  # zuqp#66: polish's sign tolerance was 1e-9 of the gradient's scale with
  # a floor of 1, and never below dual_tol (1e-12), so with terms of 1e-16
  # a multiplier of the wrong sign passed, and polish moved the point to a
  # vertex that is not optimal. The tolerance is now 1e-9 of the largest
  # term the gradient sums, unfloored: the limit test above at scales 1e-16
  # and 1e6, at the limit, just inside and just past it.
  sign_case <- function(k, s) {
    p <- qp_problem(
      diag(c(2, 0)) * s,
      c(-2, -2e-9 * k) * s,
      lower = c(-5, 0),
      upper = c(5, 3)
    )
    res <- made_up_result(
      p,
      1L,
      x = c(1 + 1e-7, 0),
      lam = c(0, 2e-9 * k * s),
      active = c(FALSE, TRUE),
      lower = c(FALSE, TRUE),
      settings = qp_settings(polish = TRUE)
    )
    attr(res, "daqp")$polished
  }
  k <- c(1 - 1e-6, 1, 1 + 1e-6)
  expect_identical(
    list(
      tiny = vapply(k, sign_case, TRUE, s = 1e-16),
      big = vapply(k, sign_case, TRUE, s = 1e6)
    ),
    list(tiny = c(TRUE, TRUE, FALSE), big = c(TRUE, TRUE, FALSE))
  )
})

test_that("an indefinite H on the proximal path is a setup error", {
  # zuqp#63: DAQP refuses an indefinite H at setup only when eps_prox is 0;
  # with eps_prox > 0, or a negative eps_prox that regularises it, its
  # proximal path solved one as "optimal". zuqp now tests H, whenever the
  # solve took the proximal path, by a pivoted Cholesky to 1e-10 of
  # max(abs(H)), and raises a zuqp_setup_error, as DAQP does for
  # eps_prox = 0. A semidefinite H on the same path is solved; a
  # negative pivot within the tolerance is taken as 0.
  indefinite <- function(eps) {
    qp_solve(
      diag(c(1, -1)),
      c(0, 0.1),
      lower = c(-1, -1),
      upper = c(1, 2),
      settings = qp_settings(eps_prox = eps)
    )
  }
  expect_error(indefinite(2), class = "zuqp_setup_error")
  expect_error(indefinite(-1.5), class = "zuqp_setup_error")
  expect_error(
    qp_solve_model(qp_model(
      diag(c(1, -1)),
      c(0, 0.1),
      lower = c(-1, -1),
      upper = c(1, 2),
      settings = qp_settings(eps_prox = 2)
    )),
    class = "zuqp_setup_error"
  )
  semi <- function(d) {
    qp_solve(
      diag(c(1, d)),
      c(-1, 0),
      lower = c(-2, -2),
      upper = c(2, 2),
      settings = qp_settings(eps_prox = 1e-3)
    )
  }
  expect_identical(
    list(semi(0)$success, semi(-1e-10 * (1 - 1e-6))$success),
    list(TRUE, TRUE)
  )
  expect_error(semi(-1e-10 * (1 + 1e-3)), class = "zuqp_setup_error")
})
