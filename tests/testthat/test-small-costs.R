# Small costs (D23, zuqp#31): DAQP stops its proximal iterations on an
# absolute test, so an LP whose costs are small came back "optimal" at a
# point that is not. zuqp scales such an LP's costs by a power of two and
# checks every optimum of the proximal path against the KKT conditions,
# relative to the problem's terms. The oracles are optima worked out by hand
# or planted (helper-small-costs.R), enumeration, and the same problem at
# unit scale, to the bit.

test_that("LPs with known optima are solved at every scale of their costs", {
  # Klee and Minty's cubes and Chvatal's example, from costs of order 1 down
  # to 1e-300: x, the duals over the scale, the value over the scale, and
  # the KKT conditions in the problem's own units.
  cases <- list(
    km3 = klee_minty(3),
    km5 = klee_minty(5),
    km7 = klee_minty(7),
    chvatal = chvatal()
  )
  scales <- 10^-c(0:12, 25, 50, 100, 150, 200, 250, 300)
  if (under_gctorture()) {
    scales <- 10^-c(0, 8, 300)
  }
  bad <- character()
  for (name in names(cases)) {
    case <- cases[[name]]
    for (s in scales) {
      res <- cold_of(scaled_case(case, s)$p)
      d <- small_cost_diff(case, res, s)
      if (length(d)) {
        bad <- c(bad, sprintf("%s at %g: %s", name, s, toString(d)))
      }
    }
  }
  expect_identical(bad, character())
})

test_that("an LP's solution at costs 2^-k f is its solution at f, to the bit", {
  # The suite's LPs (test-semidefinite.R, test-edge.R) with f scaled by a
  # power of two so that max|f| is in [1, 2), which DAQP is given as it is,
  # then by 2^-k: DAQP is given the same problem, so x, the working set and
  # the iterations are the same bits, and the duals and value are 2^-k
  # times. k stops where an entry would be subnormal, where 2^-k times is
  # no longer exact.
  unit_costs <- function(f) {
    f <- f * 2^-floor(log2(max(abs(f))))
    if (max(abs(f)) >= 2) {
      f <- f / 2
    }
    if (max(abs(f)) < 1) {
      f <- f * 2
    }
    f
  }
  lps <- list(
    km3 = klee_minty(3)$p,
    km5 = klee_minty(5)$p,
    km7 = klee_minty(7)$p,
    chvatal = chvatal()$p,
    wyndor = wyndor()$p,
    crossing = qp_problem(
      NULL,
      c(1, 1),
      A = rbind(c(1, 2), c(3, 1)),
      bl = c(4, 6),
      bu = Inf,
      lower = 0
    ),
    box = qp_problem(
      NULL,
      c(2, -3, 0.5),
      lower = c(-1, -2, 0),
      upper = c(1, 4, 5)
    )
  )
  withr::local_seed(17)
  for (j in 1:8) {
    x0 <- stats::runif(3, -1, 1)
    A <- matrix(stats::rnorm(6), 2)
    at <- as.vector(A %*% x0)
    lps[[sprintf("random %d", j)]] <- qp_problem(
      NULL,
      stats::rnorm(3),
      A = A,
      bl = at - stats::runif(2, 0.1, 1),
      bu = at + stats::runif(2, 0.1, 1),
      lower = -2,
      upper = 2
    )
  }
  ks <- c(1, 7, 20, 53, 100, 300, 600, 1000)
  if (under_gctorture()) {
    lps <- lps[c("km3", "random 1")]
    ks <- c(1, 1000)
  }
  bad <- character()
  compared <- 0L
  for (name in names(lps)) {
    p <- lps[[name]]
    p$f <- unit_costs(p$f)
    unit <- solve_raw(p)
    nonzero <- c(abs(p$f), abs(unit$duals), abs(unit$value))
    nonzero <- nonzero[nonzero > 0]
    for (k in ks[min(nonzero) * 2^-ks >= .Machine$double.xmin]) {
      q <- p
      q$f <- p$f * 2^-k
      res <- solve_raw(q)
      compared <- compared + 1L
      same <- c(
        status = identical(res$status, unit$status),
        success = isTRUE(res$success),
        x = identical(res$x, unit$x),
        daqp_x = identical(attr(res, "daqp")$x, attr(unit, "daqp")$x),
        active = identical(res$active, unit$active),
        iterations = identical(res$iterations, unit$iterations),
        duals = identical(res$duals, unit$duals * 2^-k),
        value = identical(res$value, unit$value * 2^-k),
        f_exp = identical(attr(res, "daqp")$f_exp, as.integer(k))
      )
      if (!all(same)) {
        bad <- c(
          bad,
          sprintf("%s at 2^-%d: %s", name, k, toString(names(same)[!same]))
        )
      }
    }
  }
  # Every pair is compared: no entry of these LPs is small enough for the
  # subnormal filter, which is there for an LP added later.
  expect_identical(
    list(bad = bad, compared = compared),
    list(bad = character(), compared = if (under_gctorture()) 4L else 120L)
  )
})

test_that("random LPs with a planted optimum are solved at every scale", {
  # The sweep of zuqp#31 (helper-small-costs.R's planted_lp()), cut to fit
  # CRAN: at DAQP's defaults, without D23, a third of its solves came back
  # optimal at the wrong point, from max|f| near 1e-2 down. Collected, then
  # asserted once.
  seeds <- 1001:1020
  scales <- c(10^-(0:8), 1e-100, 1e-300)
  if (under_gctorture()) {
    seeds <- 1001:1003
    scales <- c(1, 1e-4, 1e-300)
  }
  bad <- character()
  for (seed in seeds) {
    case <- planted_lp(seed)
    for (s in scales) {
      res <- qp_solve(
        NULL,
        s * case$p$f,
        A = case$p$A,
        bl = case$p$bl,
        bu = case$p$bu,
        lower = case$p$lower,
        upper = case$p$upper
      )
      d <- small_cost_diff(case, res, s, dual_tol = 1e-8)
      if (length(d)) {
        bad <- c(bad, sprintf("seed %d at %g: %s", seed, s, toString(d)))
      }
    }
  }
  expect_identical(bad, character())
})

test_that("a model updated to small costs with another optimum solves it", {
  # Klee and Minty's cube for n = 3, its optimum (0, 0, 125), updated to
  # costs 1e-7 (-1, -0.1, 0.01): the optimum moves to (5, 5, 0), rows 1 and
  # 2 active with duals 0.6 and 0.1 and the bound of x3 with -0.01, by hand
  # (-1 + 0.6 + 4 * 0.1 = 0, -0.1 + 0.1 = 0, 0.01 - 0.01 = 0). Then the same
  # costs times 2^-20, which DAQP is given as the same problem, warm from its
  # own optimum; then the cube's costs again.
  km <- klee_minty(3)
  small <- km
  small$p$f <- c(-1, -0.1, 0.01)
  small$x <- c(5, 5, 0)
  small$duals <- c(0, 0, -0.01, 0.6, 0.1, 0)
  small$value <- -5.5
  m <- model_of(km$p)
  # The model's solve with what DAQP left (src/zqp_model_run.c), D23's
  # exponent among it: it follows f.
  solve <- function() zqp_call_solve_model(m, raw = TRUE)
  first <- solve()
  qp_update(m, f = 1e-7 * small$p$f)
  moved <- solve()
  qp_update(m, f = 2^-20 * 1e-7 * small$p$f)
  warm <- solve()
  cold <- cold_of(updated(small$p, list(f = 2^-20 * 1e-7 * small$p$f)))
  qp_update(m, f = km$p$f)
  back <- solve()
  # A model made with the small costs scales them from the start.
  m <- model_of(scaled_case(small, 1e-7)$p)
  made <- solve()
  f_exp <- function(res) attr(res, "daqp")$f_exp
  expect_identical(
    list(
      first = small_cost_diff(km, first, 1),
      moved = small_cost_diff(small, moved, 1e-7),
      warm = small_cost_diff(small, warm, 2^-20 * 1e-7),
      # The warm start stands: from the optimal working set, fewer
      # iterations than the cold solve.
      fewer = warm$iterations < cold$iterations,
      back = small_cost_diff(km, back, 1),
      made = small_cost_diff(small, made, 1e-7),
      # 1e-7 is 1.68 times 2^-24.
      f_exp = c(f_exp(first), f_exp(moved), f_exp(warm), f_exp(back))
    ),
    list(
      first = character(),
      moved = character(),
      warm = character(),
      fewer = TRUE,
      back = character(),
      made = character(),
      f_exp = c(0L, 24L, 44L, 0L)
    )
  )
})

test_that("a knapsack with small profits reaches its enumerated optimum", {
  # Burkardt's P01 knapsack (test-binary.R) as an MILP, its profits times s:
  # the optimum is the best of the 1024 subsets that fit, at every s, with
  # fval_bound and abs_subopt in the objective's units (D23 scales them with
  # f). Without D23, at s = 1e-8 branch and bound stopped at 277, called
  # optimal, and at 2^-200 it cycled.
  w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
  profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
  subsets <- as.matrix(expand.grid(rep(list(0:1), 10)))
  fits <- as.vector(subsets %*% w) <= 165
  values <- as.vector(subsets %*% profit)
  best <- max(values[fits])
  best_x <- unname(as.double(subsets[fits, ][values[fits] == best, ]))
  knap <- function(s, ...) {
    qp_solve(
      NULL,
      -profit * s,
      A = matrix(w, 1),
      bl = -Inf,
      bu = 165,
      binary = 1:10,
      settings = qp_settings(...)
    )
  }
  full_nodes <- knap(1)$nodes
  scales <- c(2^-10, 2^-200, 1e-8, 1e-12, 1e-100, 1e-300)
  if (under_gctorture()) {
    scales <- 1e-8
  }
  bad <- character()
  for (s in scales) {
    res <- knap(s)
    if (!isTRUE(res$success) || !identical(res$x, best_x)) {
      bad <- c(bad, sprintf("%g: %s, x %s", s, res$status, toString(res$x)))
    }
    if (!isTRUE(abs(res$value + best * s) <= 1e-12 * best * s)) {
      bad <- c(bad, sprintf("%g: value %g", s, res$value / s))
    }
    if (!identical(knap(s, fval_bound = -310 * s)$status, "infeasible")) {
      bad <- c(bad, sprintf("%g: fval_bound below", s))
    }
    above <- knap(s, fval_bound = -308 * s)
    if (!identical(above$x, best_x)) {
      bad <- c(bad, sprintf("%g: fval_bound above", s))
    }
    loose <- knap(s, abs_subopt = 50 * s)
    loss <- (loose$value + best * s) / s
    if (!isTRUE(loose$success) || !isTRUE(loss <= 50 + 1e-9 && loss >= -1e-9)) {
      bad <- c(bad, sprintf("%g: abs_subopt loss %g", s, loss))
    }
    if (!isTRUE(loose$nodes < full_nodes)) {
      bad <- c(bad, sprintf("%g: abs_subopt took %d nodes", s, loose$nodes))
    }
  }
  expect_identical(
    list(best = best, bad = bad),
    list(best = 309, bad = character())
  )
})

test_that("polish solves the working set of a scaled LP", {
  # D20's polish sees the problem DAQP solved, whose costs are of order 1:
  # its tolerances have a floor of 1, which the caller's tiny costs would
  # sit under.
  cases <- list(km5 = klee_minty(5), chvatal = chvatal(), wyndor = wyndor())
  bad <- character()
  for (name in names(cases)) {
    case <- cases[[name]]
    for (s in c(1e-8, 1e-200)) {
      res <- solve_raw(scaled_case(case, s)$p, qp_settings(polish = TRUE))
      d <- small_cost_diff(case, res, s)
      if (length(d)) {
        bad <- c(bad, sprintf("%s at %g: %s", name, s, toString(d)))
      }
    }
  }
  # A made-up outcome of DAQP's for Wyndor Glass at costs 2^-40, which DAQP
  # is given as -(0.75, 1.25): the point (4, 3) of rows 1 and 3, whose
  # multipliers by hand are -1.125 and 0.625, the first of the wrong sign.
  # Polish, on the scaled problem, sees the wrong sign and keeps DAQP's
  # point, whose stationarity is off by 1.125 / 1.875 = 0.6: optimal_inexact.
  made <- made_up_result(
    scaled_case(wyndor(), 2^-40)$p,
    1L,
    x = c(4, 3) + 1e-7,
    lam = c(0, 0, 0, 0, 0.625),
    active = c(FALSE, FALSE, TRUE, FALSE, TRUE),
    lower = rep(FALSE, 5),
    n_prox = 2L,
    settings = qp_settings(polish = TRUE)
  )
  expect_identical(
    list(
      bad = bad,
      polished = attr(made, "daqp")$polished,
      status = made$status,
      success = made$success,
      kkt = isTRUE(all.equal(attr(made, "daqp")$kkt, 0.6))
    ),
    list(
      bad = character(),
      polished = FALSE,
      status = "optimal_inexact",
      success = FALSE,
      kkt = TRUE
    )
  )
})

test_that("the check flags a semidefinite QP that stopped short", {
  # H = diag(1, 0, 0) on Klee and Minty's cube: x2 and x3 are in H's null
  # space, where the proximal iterations stop on DAQP's absolute test.
  # Scaling is for LPs only, so at costs 1e-7 DAQP reports a point that is
  # not optimal with exit flag 1; the check calls it optimal_inexact, with
  # its point and no duals (D16, D18). At costs of order 1 it is optimal.
  km <- klee_minty(3)$p
  qp <- function(s) {
    solve_raw(qp_problem(
      diag(c(1, 0, 0)),
      s * km$f,
      A = km$A,
      bl = km$bl,
      bu = km$bu,
      lower = km$lower
    ))
  }
  unit <- qp(1)
  res <- qp(1e-7)
  expect_identical(
    list(
      unit = list(unit$status, unit$success, attr(unit, "daqp")$f_exp),
      status = res$status,
      code = res$code,
      success = res$success,
      point = !anyNA(res$x) && all(is.finite(res$x)),
      duals = res$duals,
      active = res$active,
      regularised = res$regularised,
      flagged = attr(res, "daqp")$kkt > 1e-4
    ),
    list(
      unit = list("optimal", TRUE, 0L),
      status = "optimal_inexact",
      code = 1L,
      success = FALSE,
      point = TRUE,
      duals = rep(NA_real_, 6),
      active = rep(NA, 6),
      regularised = TRUE,
      flagged = TRUE
    )
  )
})

test_that("the check's threshold is 1e-4, relative to the problem's terms", {
  # A made-up optimum of DAQP's for min 1/2 x1^2 - x1 + d x2 on a box,
  # x = (1, 0.5) with no constraint active: H x + f = (0, d), and the
  # largest term is 1, so the check reads d. 1e-4 passes, one part in a
  # million more fails; without the proximal path (n_prox = 0) there is no
  # check, nor for exit flag 2 (soft_optimal).
  made <- function(d, n_prox = 2L, code = 1L) {
    made_up_result(
      qp_problem(diag(c(1, 0)), c(-1, d), lower = c(-5, 0), upper = c(5, 3)),
      code,
      x = c(1, 0.5),
      n_prox = n_prox
    )
  }
  out <- list()
  d <- c(below = 1e-4 * (1 - 1e-6), at = 1e-4, above = 1e-4 * (1 + 1e-6))
  for (name in names(d)) {
    res <- made(d[[name]])
    out[[name]] <- list(res$status, res$success, attr(res, "daqp")$kkt)
  }
  res <- made(0.5, n_prox = 0L)
  out[["no prox"]] <- list(res$status, res$success, attr(res, "daqp")$kkt)
  res <- made(0.5, code = 2L)
  out[["soft"]] <- list(res$status, res$success, attr(res, "daqp")$kkt)
  expect_identical(
    out,
    list(
      below = list("optimal", TRUE, d[["below"]]),
      at = list("optimal", TRUE, d[["at"]]),
      above = list("optimal_inexact", FALSE, d[["above"]]),
      "no prox" = list("optimal", TRUE, NA_real_),
      soft = list("soft_optimal", TRUE, NA_real_)
    )
  )
})

test_that("an LP's costs are scaled when they are all below 1, and only then", {
  # D23's trigger and cap, on the problem DAQP is given (daqp_view()): max|f|
  # just below 1 is doubled, 1 and above are untouched to the bit, a QP is
  # never scaled; the exponent puts max|f| in [1, 2) up to 2^1023, the
  # largest power of two a double holds, and a smaller subnormal max|f| is
  # scaled by 2^1023 to below 1.
  view <- function(f, H = NULL) {
    v <- daqp_view(qp_problem(H, f, lower = 0, upper = 1))
    list(f_exp = v$f_exp, f = v$f)
  }
  below <- 1 - 2^-53
  expect_identical(
    list(
      below = view(c(below, -0.25)),
      one = view(c(1, -0.25)),
      above = view(c(1 + 2^-52, -0.25)),
      five = view(c(-5, 0.25)),
      qp = view(c(1e-7, 0), H = diag(2)),
      zero = view(c(0, 0)),
      normal = view(c(2^-1022, -2^-1030)),
      edge = view(c(2^-1023, 0)),
      capped = view(c(2^-1024, 0)),
      deep = view(c(-2^-1074, 0))
    ),
    list(
      below = list(f_exp = 1L, f = c(2 - 2^-52, -0.5)),
      one = list(f_exp = 0L, f = c(1, -0.25)),
      above = list(f_exp = 0L, f = c(1 + 2^-52, -0.25)),
      five = list(f_exp = 0L, f = c(-5, 0.25)),
      qp = list(f_exp = 0L, f = c(1e-7, 0)),
      zero = list(f_exp = 0L, f = c(0, 0)),
      normal = list(f_exp = 1022L, f = c(1, -2^-8)),
      edge = list(f_exp = 1023L, f = c(1, 0)),
      capped = list(f_exp = 1023L, f = c(0.5, 0)),
      deep = list(f_exp = 1023L, f = c(-2^-51, 0))
    )
  )
})

test_that("an LP with no costs, and one with subnormal costs, are handled", {
  # f = 0: every feasible point is optimal, nothing is scaled, and the duals
  # are 0. Costs of Klee and Minty's cube times 2^-1025 (max|f| = 2^-1023,
  # subnormal) are scaled to -(1, 1/2, 1/4) exactly and solved; times
  # 2^-1072 they are scaled by 2^1023 only, to max|f| = 2^-47, where DAQP's
  # absolute test stops short again and the check calls it optimal_inexact.
  km <- klee_minty(3)
  zero <- solve_raw(qp_problem(
    NULL,
    c(0, 0, 0),
    A = km$p$A,
    bl = km$p$bl,
    bu = km$p$bu,
    lower = km$p$lower
  ))
  edge <- solve_raw(scaled_case(km, 2^-1025)$p)
  deep <- solve_raw(scaled_case(km, 2^-1072)$p)
  zero_feasible <- all(zero$x >= 0) &&
    all(km$p$A %*% zero$x <= km$p$bu + 1e-9)
  expect_identical(
    list(
      zero = list(
        zero$status,
        zero$success,
        zero$value,
        zero$duals,
        attr(zero, "daqp")$f_exp,
        zero_feasible
      ),
      edge = list(
        attr(edge, "daqp")$f_exp,
        small_cost_diff(km, edge, 2^-1025)
      ),
      deep = list(
        attr(deep, "daqp")$f_exp,
        deep$status,
        deep$code,
        deep$success,
        anyNA(deep$x),
        deep$duals
      )
    ),
    list(
      zero = list("optimal", TRUE, 0, rep(0, 6), 0L, TRUE),
      edge = list(1023L, character()),
      deep = list(1023L, "optimal_inexact", 1L, FALSE, FALSE, rep(NA_real_, 6))
    )
  )
})
