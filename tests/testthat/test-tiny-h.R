# zuqp#50 and zuqp#52: a QP whose costs dwarf its curvature over its box,
# kappa = max|f| / (max|H_jj| max(1, b)) above 1e7 with b the largest size of
# a bound, is all but an LP to DAQP. Forming its LDP subtracts numbers of
# size max|f| / H to get x, and on main a positive definite H lost about
# kappa times the rounding there: points off their constraints, or not
# optimal, came back as successes, binaries included. When every variable
# has two finite bounds and eps_prox is automatic, zuqp gives DAQP its
# automatic size made positive, so that DAQP solves the problem by proximal
# iterations (design section 8, D23). The oracles are optima certified by
# the KKT system of their active sets (kkt_certified()), enumeration of the
# binaries over such leaves, and the problem DAQP receives (daqp_view()).

test_that("a boxed QP whose costs dwarf H is solved at its certified optimum", {
  # hscale.R's pd_H family (zuqp#47, #50): H positive definite times s,
  # costs of order 1, every variable boxed and two rows. On main, 19 of
  # these 120 solves were successes off the optimum, up to 280% of x. The
  # optimum is certified from a guess: the solve's own point, or else a
  # solve with eps_prox 1e-6 (zuqp's rule by hand); every one of them is.
  withr::local_seed(50)
  out <- list()
  certified <- 0L
  for (i in 1:40) {
    b <- random_miqp(sample(4:8, 1), 1, 2)
    p0 <- qp_problem(b$H, b$f, b$A, b$bl, b$bu, b$lower, b$upper)
    for (s in c(1e-10, 1e-12, 1e-15)) {
      p <- updated(p0, list(H = p0$H * s))
      res <- cold_of(p)
      o <- kkt_certified(p, res$x)
      if (is.null(o)) {
        o <- kkt_certified(p, cold_of(p, qp_settings(eps_prox = 1e-6))$x)
      }
      if (is.null(o)) {
        next
      }
      certified <- certified + 1L
      diff <- c(
        if (!isTRUE(res$success)) sprintf("status %s", res$status),
        if (isTRUE(res$success) && rel_err(res$x, o$x) > 1e-8) {
          sprintf("x off by %g", rel_err(res$x, o$x))
        },
        if (
          isTRUE(res$success) && abs(res$value - o$value) > 1e-8 * abs(o$value)
        ) {
          sprintf("value %.12g, certified %.12g", res$value, o$value)
        },
        if (!isTRUE(res$regularised)) "not on the proximal path"
      )
      if (length(diff)) out[[sprintf("%d at %g", i, s)]] <- diff
    }
  }
  expect_identical(
    list(certified = certified, out = out),
    list(certified = 120L, out = list())
  )
})

test_that("a boxed MIQP whose costs dwarf H finds its enumerated optimum", {
  # zuqp#52, #50's binary twin: random MIQPs with 1 to 3 binaries, every
  # variable boxed, H times s and costs of order 1 (set.seed(17), the
  # issue's family). On main 89 of these 90 were wrong successes, none of
  # them reaching the re-solve (n_prox 0). The oracle enumerates the
  # binaries, each leaf a certified KKT point (certified_leaf()). With the
  # rule the branch and bound is on the proximal path and its leaf is
  # solved again. One at 1e-12 is right but flagged rather than reported on
  # macOS arm64 and a success on x86_64 Linux, so at least 89 succeed.
  withr::local_seed(17)
  wrong <- list()
  successes <- 0L
  for (i in 1:30) {
    b <- random_miqp(sample(4:8, 1), sample(1:3, 1), 2)
    for (s in c(1e-9, 1e-10, 1e-12)) {
      p <- b
      p$H <- b$H * s
      leaf <- p
      leaf$binary <- NULL
      ora <- enumerate_binaries(leaf, p[["binary"]], leaf = certified_leaf)
      res <- solve_binary(p)
      successes <- successes + isTRUE(res$success)
      w <- wrong_success(res, ora, p)
      if (length(w)) wrong[[sprintf("%d at %g", i, s)]] <- w
    }
  }
  expect_identical(
    list(successes = successes >= 89L, wrong = wrong),
    list(successes = TRUE, wrong = list())
  )
})

test_that("DAQP is given a positive eps_prox only for a boxed QP above kappa 1e7", {
  # min 1/2 (x1^2 + x2^2 / 2) + c x1 - c x2 / 2 over the box [-b, b]^2:
  # kappa is |c| / max(1, b). Straddled by one bit at 1e7, with bounds of
  # 10 and of 0.5; a variable with one infinite bound, an LP and an eps_prox
  # the caller set are left as they are, and an automatic eps_prox of
  # another size is made positive. A binary is boxed, so a branch and bound
  # takes the rule too (zuqp#52). The optimum is (-b, b) in each.
  at <- function(c, b = 1, upper = b, settings = qp_settings(), binary = NULL) {
    p <- qp_problem(diag(c(1, 0.5)), c(c, -c / 2), lower = -b, upper = upper)
    p$binary <- binary
    daqp_view(p, settings)$settings$eps_prox
  }
  up <- function(x) x * (1 + .Machine$double.eps)
  down <- function(x) x * (1 - .Machine$double.eps / 2)
  expect_gt(up(1e7), 1e7)
  expect_lt(down(1e7), 1e7)
  p <- qp_problem(
    diag(c(1, 0.5)),
    c(up(1e7), -up(1e7) / 2),
    lower = -1,
    upper = 1
  )
  below <- updated(p, list(f = c(1e7, -5e6)))
  res <- lapply(list(below = below, above = p), cold_of)
  expect_identical(
    list(
      at = at(1e7),
      below = at(down(1e7)),
      above = at(up(1e7)),
      negative = at(-up(1e7)),
      b10 = at(1e8, b = 10),
      b10_above = at(up(1e8), b = 10),
      b_half = at(up(1e7), b = 0.5),
      unbounded = at(1e300, upper = c(1, Inf)),
      set = at(1e300, settings = qp_settings(eps_prox = 1e-5)),
      zero = at(1e300, settings = qp_settings(eps_prox = 0)),
      other_size = at(1e300, settings = qp_settings(eps_prox = -1e-4)),
      binary = at(up(1e7), binary = 1L),
      binary_below = at(1e7, binary = 1L),
      solved = lapply(res, function(r) list(r$status, r$x, r$regularised))
    ),
    list(
      at = -1e-6,
      below = -1e-6,
      above = 1e-6,
      negative = 1e-6,
      b10 = -1e-6,
      b10_above = 1e-6,
      b_half = 1e-6,
      unbounded = -1e-6,
      set = 1e-5,
      zero = 0,
      other_size = 1e-4,
      binary = 1e-6,
      binary_below = -1e-6,
      solved = list(
        below = list("optimal", c(-1, 1), FALSE),
        above = list("optimal", c(-1, 1), TRUE)
      )
    )
  )
})

test_that("kappa reads H's diagonal, one-shot and in a model", {
  # zuqp#74: kappa = max|f| / (max|H_jj| max(1, b)). H = diag(1, 100) and
  # f = (1e9, -5e8) on [-1, 1]^2 put it at 1e7, the ratio, where the first
  # column's largest entry, 1, would put it at 1e9: left as it is at 1e7,
  # made positive one bit above.
  up <- function(x) x * (1 + .Machine$double.eps)
  at <- function(c) {
    daqp_view(qp_problem(diag(c(1, 100)), c(c, -5e8), lower = -1, upper = 1))$
      settings$eps_prox
  }
  m <- qp_model(diag(c(1, 100)), c(1e9, -5e8), lower = -1, upper = 1)
  expect_identical(
    list(at = at(1e9), above = at(up(1e9)), model = model_settings(m)$eps_prox),
    list(at = -1e-6, above = 1e-6, model = -1e-6)
  )
})

test_that("a model's eps_prox follows its updates across the rule, warm as cold", {
  # model50.R's walk (zuqp#50): a pd_H problem at 1e-12, then updates that
  # take it out of the rule and back by each route, f, H and the bounds (a
  # variable's upper bound made infinite, then finite again).
  # Each warm solve against the cold solve of the problem the model holds
  # (warm_cold_diff()), on the same path (`regularised`, so that the model
  # factored H again), and the model's eps_prox against the cold problem's
  # (daqp_view()). On main warm and cold differed on 14 of 360
  # such solves.
  withr::local_seed(50)
  out <- list()
  for (i in 1:8) {
    b <- random_miqp(sample(4:8, 1), 1, 2)
    p <- qp_problem(b$H * 1e-12, b$f, b$A, b$bl, b$bu, b$lower, b$upper)
    m <- model_of(p)
    steps <- list(
      setup = list(),
      f_out = list(f = b$f * 1e-9),
      f_in = list(f = b$f),
      H_out = list(H = b$H * 1e-6),
      H_in = list(H = b$H * 1e-12),
      bounds = list(lower = b$lower * 2, upper = b$upper * 2),
      unboxed = list(upper = c(Inf, b$upper[-1])),
      boxed = list(upper = b$upper),
      out_again = list(f = b$f * 1e-9),
      bounds_back = list(lower = b$lower, upper = b$upper),
      in_again = list(f = b$f)
    )
    for (name in names(steps)) {
      if (length(steps[[name]])) {
        update_with(m, steps[[name]])
        p <- updated(p, steps[[name]])
      }
      eps <- model_settings(m)$eps_prox
      warm <- qp_solve_model(m)
      cold <- cold_of(p)
      diff <- c(
        warm_cold_diff(p, warm, cold, tol = 1e-7),
        # A new eps_prox is a new factor: the model's path is the cold one's.
        if (!identical(warm$regularised, cold$regularised)) "regularised",
        if (!identical(eps, daqp_view(p)$settings$eps_prox)) {
          sprintf("eps_prox %g, cold %g", eps, daqp_view(p)$settings$eps_prox)
        }
      )
      out[[sprintf("%d %s", i, name)]] <- c(eps = eps, diffs = length(diff))
    }
  }
  forced <- c("setup", "f_in", "H_in", "bounds", "boxed", "in_again")
  want <- lapply(names(out), function(key) {
    c(
      eps = if (sub("^[0-9]+ ", "", key) %in% forced) 1e-6 else -1e-6,
      diffs = 0
    )
  })
  names(want) <- names(out)
  expect_identical(out, want)
})

test_that("a problem below the rule reaches DAQP with the caller's eps_prox", {
  # The suite's families, at the scales the other remedies were measured
  # at: positive definite and semidefinite QPs and MIQPs with costs times
  # 1 to 1e-9, H and f small together (zuqp#47's pd_Hf), strictly convex
  # QPs with unbounded variables, and LPs. None has kappa above 1e7 with
  # every variable boxed, so DAQP is given eps_prox as the caller set it,
  # the default or 1e-5, and solves them as before (design section 8).
  withr::local_seed(51)
  problems <- list()
  for (i in 1:12) {
    n <- sample(4:8, 1)
    s <- c(1, 1e-3, 1e-6, 1e-9)[(i %% 4) + 1]
    pd <- random_miqp(n, sample(1:3, 1), 2)
    semi <- random_miqp(n, 1, 2, rank = sample(1:(n - 1), 1))
    problems[[sprintf("miqp %d", i)]] <- updated(pd, list(f = pd$f * s))
    pd$binary <- NULL
    semi$binary <- NULL
    problems[[sprintf("pd %d", i)]] <- updated(pd, list(f = pd$f * s))
    problems[[sprintf("semi %d", i)]] <- updated(semi, list(f = semi$f * s))
    problems[[sprintf("pd_Hf %d", i)]] <- updated(
      pd,
      list(H = pd$H * 1e-12, f = pd$f * 1e-12)
    )
    problems[[sprintf("unboxed %d", i)]] <- random_convex_qp(n, 2)
    problems[[sprintf("lp %d", i)]] <- planted_lp(3000 + i)$p
  }
  eps <- function(settings) {
    vapply(problems, function(p) daqp_view(p, settings)$settings$eps_prox, 1)
  }
  expect_identical(
    list(
      default = unique(eps(qp_settings())),
      set = unique(eps(qp_settings(eps_prox = 1e-5)))
    ),
    list(default = -1e-6, set = 1e-5)
  )
})

test_that("a success meets its bounds and rows, and a forced proximal path is polished", {
  # zuqp#60: DAQP's proximal stop is a step test, so with costs that dwarf
  # H it could stop at a point that breaks a row by far more than
  # primal_tol, as "optimal". zuqp now checks every success's primal
  # feasibility, the largest violation over max(1, every finite side,
  # every row's value), against primal_tol, and polishes whenever it made
  # eps_prox positive itself (D23's Proximal). The review's four cases:
  # each a success within primal_tol of its constraints, or no success.
  viol <- function(x, A, bl, bu, lo, up) {
    ax <- if (is.null(A)) numeric() else as.vector(A %*% x)
    v <- c(x, ax)
    sides <- c(lo, bl, up, bu)
    big <- max(1, abs(sides[is.finite(sides)]), abs(ax))
    max(0, c(lo, bl) - v, v - c(up, bu)) / big
  }
  ok <- function(r, A, bl, bu, lo, up) {
    !isTRUE(r$success) || viol(r$x, A, bl, bu, lo, up) <= 1e-6
  }
  A1 <- matrix(c(2, 0), 1)
  r1 <- qp_solve(
    diag(2) * 1.6e-4,
    c(-2.3e8, 8e7),
    A1,
    bl = -0.9,
    bu = 0.6,
    lower = c(-0.3, -0.5),
    upper = c(1.6, 0.4)
  )
  A2 <- matrix(c(3, -1), 1)
  r2 <- qp_solve(
    diag(2) * 1e-8,
    c(-8e7, 9e7),
    A2,
    bl = 0.05,
    bu = 1.95,
    lower = c(-1.8, -1.8),
    upper = c(-0.6, -0.1)
  )
  A3 <- matrix(c(1.5, -0.1), 1)
  r3 <- qp_solve(
    matrix(0, 2, 2),
    c(-500, 1300) * 1e4,
    A3,
    bl = -1.3,
    bu = 0.7,
    lower = c(-0.3, -Inf),
    upper = c(Inf, -1.5)
  )
  A4 <- matrix(1, 1, 2)
  r4 <- qp_solve(NULL, 1e12 * c(1, 2), A = A4, bl = 1, bu = Inf, lower = 0)
  expect_identical(
    list(
      boxed = ok(r1, A1, -0.9, 0.6, c(-0.3, -0.5), c(1.6, 0.4)),
      infeasible = r2$success,
      zero_h = ok(r3, A3, -1.3, 0.7, c(-0.3, -Inf), c(Inf, -1.5)),
      lp = ok(r4, A4, 1, Inf, c(0, 0), c(Inf, Inf))
    ),
    list(boxed = TRUE, infeasible = FALSE, zero_h = TRUE, lp = TRUE)
  )
})
