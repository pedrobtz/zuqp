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
  # zuqp's eta relative to the costs (zuqp#42) now solves this one, so the
  # test sets DAQP's absolute 1e-6 itself, to keep the check's test.
  km <- klee_minty(3)$p
  qp <- function(s) {
    solve_raw(
      qp_problem(
        diag(c(1, 0, 0)),
        s * km$f,
        A = km$A,
        bl = km$bl,
        bu = km$bu,
        lower = km$lower
      ),
      settings = qp_settings(eta_prox = 1e-6)
    )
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

test_that("a QP whose costs are small is solved to its certified optimum", {
  # zuqp#42: three QPs of the expert's sweep at costs times 1e-6
  # (s1_small_cost_cases()), each a wrong success on main, 356%, 99% and
  # 0.11% of the value off. With eta relative to the costs DAQP's stop
  # bounds the stationarity residual relative to them, and each is solved
  # to its optimum, certified by its active set's KKT system. The same
  # with DAQP's automatic eta set by hand (1e-6) still stops short, so the
  # fixture holds the failure it was taken for.
  out <- list()
  for (name in names(s1_small_cost_cases())) {
    case <- s1_small_cost_cases()[[name]]
    p <- case$problem
    solve <- function(settings) {
      qp_solve(
        p$H,
        p$f,
        A = p$A,
        bl = p$bl,
        bu = p$bu,
        lower = p$lower,
        upper = p$upper,
        settings = settings
      )
    }
    out[[name]] <- list(
      default = certified_diff(solve(qp_settings()), case),
      polish = certified_diff(solve(qp_settings(polish = TRUE)), case),
      absolute = length(certified_diff(solve(qp_settings(eta_prox = 1e-6)), case)) > 0
    )
  }
  expect_identical(
    out,
    stats::setNames(
      rep(
        list(list(default = character(), polish = character(), absolute = TRUE)),
        3
      ),
      c("j17", "j44", "j239")
    )
  )
})

test_that("a QP's eta is relative to its costs below 1, and DAQP's own from 1", {
  # zuqp#42, on the settings DAQP is given (daqp_view()): for a QP with
  # max|f| in (0, 1) and the automatic eta_prox, 1e-6 max|f|; DAQP's
  # automatic -1 from max|f| = 1 up, for f = 0 and for an LP, whose costs
  # are scaled instead (D23). H = diag(2, 0) on the box [-10, 10]^2, so
  # the floor, 2e-9, is below every max|f| here.
  eta <- function(big, H = diag(c(2, 0))) {
    v <- daqp_view(qp_problem(H, c(big, -big / 2), lower = -10, upper = 10))
    v$settings$eta_prox
  }
  expect_identical(
    list(
      below = eta(1 - 2^-53),
      one = eta(1),
      above = eta(1 + 2^-52),
      small = eta(-3e-7),
      zero = eta(0),
      lp = eta(3e-7, H = NULL)
    ),
    list(
      below = 1e-6 * (1 - 2^-53),
      one = -1,
      above = -1,
      small = 1e-6 * 3e-7,
      zero = -1,
      lp = -1
    )
  )
})

test_that("an eta_prox the caller set stands, and dual_tol tightens eta as in DAQP", {
  # zuqp#42: a set eta_prox (0 included) is DAQP's, whatever the costs; any
  # negative one is automatic. A dual_tol other than DAQP's default makes
  # the automatic value 0.1 dual_tol when that is below 1e-6, as
  # daqp_prox.c:89-101 does, and the relative eta follows it.
  eta <- function(...) {
    p <- qp_problem(diag(c(2, 0)), c(3e-7, -1e-7), lower = -10, upper = 10)
    daqp_view(p, qp_settings(...))$settings$eta_prox
  }
  expect_identical(
    list(
      set = eta(eta_prox = 1e-6),
      zero = eta(eta_prox = 0),
      negative = eta(eta_prox = -5),
      tight = eta(dual_tol = 1e-9),
      loose = eta(dual_tol = 1e-3),
      default = eta(dual_tol = 1e-12)
    ),
    list(
      set = 1e-6,
      zero = 0,
      negative = 1e-6 * 3e-7,
      tight = (0.1 * 1e-9) * 3e-7,
      loose = 1e-6 * 3e-7,
      default = 1e-6 * 3e-7
    )
  )
})

test_that("eta has a floor from H and the bounds, so that tiny costs stop", {
  # zuqp#42: eta is 1e-6 max(max|f|, 1e-10 max|H_jj| max(1, the largest
  # finite |bound| of a variable)), and from 1 up DAQP's own. At costs of
  # 1e-300 the floor is what DAQP gets, and the solve stops: optimal_inexact
  # from D23's check, never a success at the wrong point. An eta of 1e-6
  # max|f| alone, below rounding in H x, runs to the iteration limit.
  view <- function(H, f, b) {
    daqp_view(qp_problem(H, f, lower = -b, upper = b))$settings$eta_prox
  }
  p <- qp_problem(diag(c(1, 0)), c(-1e-300, -2e-300), lower = -10, upper = 10)
  floor <- qp_solve(p$H, p$f, lower = p$lower, upper = p$upper)
  bare <- qp_solve(
    p$H,
    p$f,
    lower = p$lower,
    upper = p$upper,
    settings = qp_settings(eta_prox = 1e-6 * 2e-300)
  )
  expect_identical(
    list(
      bounds = view(diag(c(2, 0)), c(1e-300, 0), 10),
      none = view(diag(c(2, 0)), c(1e-300, 0), Inf),
      narrow = view(diag(c(0.5, 0)), c(1e-300, 0), 0.5),
      own = view(diag(c(1e8, 0)), c(1e-300, 0), 1e3),
      floor = list(floor$status, floor$success),
      bare = bare$status
    ),
    list(
      bounds = 1e-6 * (1e-10 * 2 * 10),
      none = 1e-6 * (1e-10 * 2),
      narrow = 1e-6 * (1e-10 * 0.5),
      own = -1,
      floor = list("optimal_inexact", FALSE),
      bare = "iteration_limit"
    )
  )
})

test_that("eta's floor reads H's diagonal, one-shot and in a model", {
  # zuqp#74: the floor is 1e-10 max|H_jj| max(1, b), b = 10 here. With H =
  # diag(1, 100) the first column's largest entry is 1, the diagonal's
  # 100; with [[1, 50], [50, 2]] the largest entry is off the diagonal.
  view <- function(H) {
    daqp_view(qp_problem(H, c(1e-300, 0), lower = -10, upper = 10))$settings$
      eta_prox
  }
  m <- qp_model(diag(c(1, 100)), c(1e-300, 0), lower = -10, upper = 10)
  expect_identical(
    list(
      diagonal = view(diag(c(1, 100))),
      off = view(matrix(c(1, 50, 50, 2), 2)),
      model = model_settings(m)$eta_prox
    ),
    list(
      diagonal = 1e-6 * (1e-10 * 100 * 10),
      off = 1e-6 * (1e-10 * 2 * 10),
      model = 1e-6 * (1e-10 * 100 * 10)
    )
  )
})

test_that("a QP's eta leaves positive definite solves as they were", {
  # zuqp#42: DAQP reads eta only on the proximal path, so a positive
  # definite QP with small costs, which is given an eta now, is solved to
  # the bit as with any other eta_prox; an LP's settings are untouched
  # (the eta test above).
  withr::local_seed(42)
  p <- random_convex_qp(6, 3)
  p$f <- p$f * 1e-6
  solve <- function(eta) {
    untimed(qp_solve(
      p$H,
      p$f,
      A = p$A,
      bl = p$bl,
      bu = p$bu,
      lower = p$lower,
      upper = p$upper,
      settings = qp_settings(eta_prox = eta)
    ))
  }
  auto <- solve(-1)
  expect_identical(
    list(auto$status, solve(1e-300), solve(1)),
    list("optimal", auto, auto)
  )
})

test_that("a model's eta follows its updates of f, H and the bounds", {
  # zuqp#42: a model forms eta again whenever f, H or a variable's bounds
  # change, from what it then holds, so its settings are those of a cold
  # solve of the same problem (daqp_view()). And a model updated to an S1
  # case's small costs solves it warm as cold, to the certified optimum.
  p <- qp_problem(diag(c(2, 0)), c(1e-300, 0), lower = -10, upper = 10)
  m <- model_of(p)
  eta <- list(made = model_settings(m)$eta_prox)
  steps <- list(
    H = list(H = diag(c(8, 0))),
    bounds = list(lower = -100, upper = 100),
    f = list(f = c(3e-7, 0)),
    large = list(f = c(3, 0))
  )
  for (name in names(steps)) {
    update_with(m, steps[[name]])
    p <- updated(p, steps[[name]])
    eta[[name]] <- c(
      model_settings(m)$eta_prox,
      daqp_view(p)$settings$eta_prox
    )
  }
  case <- s1_small_cost_cases()$j17
  q <- case$problem
  s1 <- model_of(updated(q, list(f = q$f * 1e6)))
  qp_update(s1, f = q$f)
  warm <- qp_solve_model(s1)
  expect_identical(
    list(
      eta = eta,
      s1 = list(
        warm_cold_diff(q, warm, cold_of(q)),
        certified_diff(warm, case)
      )
    ),
    list(
      eta = list(
        made = 1e-6 * (1e-10 * 2 * 10),
        H = rep(1e-6 * (1e-10 * 8 * 10), 2),
        bounds = rep(1e-6 * (1e-10 * 8 * 100), 2),
        f = rep(1e-6 * 3e-7, 2),
        large = c(-1, -1)
      ),
      s1 = list(character(), character())
    )
  )
})

test_that("a branch and bound's re-solved leaf is given its own eta", {
  # zuqp#42: Klee-Minty with x1 binary and H = diag(1, 0, 0) at costs 1e-7
  # (km_binary()), DAQP's incumbent made up at the leaf x1 = 0. On main the
  # re-solve of that leaf stopped short at rho 0.5 and the result had no
  # success; with eta relative to the leaf's costs it is the leaf's optimum,
  # (0, 0, 125), worked out by hand (km_leaf()), which is the problem's.
  km <- km_binary(diag(c(1, 0, 0)), s = 1e-7)
  res <- made_up_result(km, 1L, x = c(0, 0, 125), n_prox = 2L)
  ora <- enumerate_binaries(km, km$binary, leaf = km_leaf)
  expect_identical(
    list(
      status = res$status,
      success = res$success,
      resolve = attr(res, "daqp")$resolve_code,
      leaf = attr(res, "daqp")$resolve_kkt <= 1e-8,
      wrong = wrong_success(res, ora, km),
      x = res$x
    ),
    list(
      status = "optimal",
      success = TRUE,
      resolve = 1L,
      leaf = TRUE,
      wrong = character(),
      x = c(0, 0, 125)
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

test_that("an H of zeros is scaled as an LP is", {
  # zuqp#65: D23 scaled an LP's small costs but not those of the same LP
  # given as H = 0, so a mixed-integer LP with costs near 1e-6 came back
  # "optimal" well off its optimum. The review's case, against the same
  # problem with H = NULL; and the exponent DAQP is given, the same for
  # both, and 0 once H has one entry not 0.
  f <- c(8.7e-07, -1.03e-06, 6.9e-07)
  A <- matrix(c(3, -1, -1, 2, -3, 0), 2)
  bl <- c(-2.61976318410598, -2.8351617641747)
  bu <- c(2.1827865797095, 3.47382840048522)
  solve <- function(H) {
    qp_solve(H, f, A, bl, bu, c(0, 1, 0), c(1, 2, 1), binary = 1:3)
  }
  zero <- solve(matrix(0, 3, 3))
  lp <- solve(NULL)
  exponent <- function(H) {
    daqp_view(qp_problem(H, f, A, bl, bu, c(0, 1, 0), c(1, 2, 1)))$f_exp
  }
  one <- matrix(0, 3, 3)
  one[2, 2] <- 1e-3
  expect_identical(
    list(
      lp = lp$success,
      zero = list(
        zero$success,
        abs(zero$value - lp$value) <= 1e-9 * abs(lp$value)
      ),
      f_exp = c(exponent(NULL), exponent(matrix(0, 3, 3)), exponent(one))
    ),
    list(lp = TRUE, zero = list(TRUE, TRUE), f_exp = c(20L, 20L, 0L))
  )
})

test_that("an LP's check is per variable, so a small cost beside a large one counts", {
  # zuqp#67: D23's check divides the largest residual by the largest term
  # of the whole problem, so an LP with costs 1e-6 and 1 stopped at x1 = 1,
  # the wrong side for its cost of 1e-6, and passed: the residual 1e-6 is
  # small beside 1. For an LP the check is now each variable's residual
  # over its own terms, with a floor of 1e-11 of the largest. The review's
  # case, with polish and without: the optimum (-1, 0), or no success.
  right <- function(polish) {
    r <- qp_solve(
      NULL,
      c(1e-6, 1),
      lower = c(-1, 0),
      upper = c(1, 1),
      settings = qp_settings(polish = polish)
    )
    !isTRUE(r$success) || isTRUE(all.equal(r$x, c(-1, 0), tolerance = 1e-8))
  }
  expect_identical(c(right(FALSE), right(TRUE)), c(TRUE, TRUE))
})
