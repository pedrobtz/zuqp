# The one-flip check (zuqp#40, D18 as amended a second time). When the
# re-solve of DAQP's incumbent's leaf passes, the leaf is right, but the
# tree may have chosen the wrong binaries. The leaf's multipliers bound
# every other leaf (zqp_leaf_bound()): when they certify it, nothing more is
# solved. Otherwise the leaves one binary away whose bound allows a better
# one are solved, and a better one is the point reported: a success with
# one binary, or when its own multipliers certify it, and optimal_inexact
# without success otherwise. The oracles are enumeration, with leaves
# worked out by hand (km_leaf()) or certified in base R, and made-up
# incumbents on leaves whose values are known.

test_that("Klee-Minty boxed at 1e7 with costs 1e-2 reaches the optimum", {
  # zuqp#40's repro: H = diag(0, 1, 0), x1 binary, b3 = 1e7 and x3 boxed by
  # it, costs times 1e-2. On main on macOS arm64 DAQP's incumbent is the
  # leaf of x1 = 1, (1, 0, 1e7 - 8), 4e-7 worse than (0, 0, 1e7) relative,
  # and its re-solve passes: a wrong success. Its multipliers do not
  # certify the leaf of x1 = 0, which is solved, is better, and with one
  # binary is every leaf. Where DAQP's incumbent is the right leaf (Linux
  # gcc at -O0), nothing better is found. Either way the result is the
  # optimum, a success.
  p <- km_binary(diag(c(0, 1, 0)), s = 1e-2, b3 = 1e7, box = TRUE)
  ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
  res <- solve_raw(p)
  raw <- attr(res, "daqp")
  wrong_leaf <- raw$x[1] > 0.5
  expect_identical(
    list(
      status = res$status,
      success = res$success,
      x = max(abs(res$x - c(0, 0, 1e7))) <= 1e-6 * 1e7,
      value = abs(res$value - ora$value) <= 1e-12 * abs(ora$value),
      better = raw$resolve_better,
      flipped = !wrong_leaf ||
        (raw$resolve_flips == 1L && raw$resolve_bound > 1)
    ),
    list(
      status = "optimal",
      success = TRUE,
      x = TRUE,
      value = TRUE,
      better = wrong_leaf,
      flipped = TRUE
    )
  )
})

test_that("S1 case 238's better leaf is reported, without success", {
  # Three binaries. On main DAQP's incumbent is the leaf of the upper
  # sides, 0.86% worse than the optimum, the leaf one flip away; that leaf
  # is found and reported, but its multipliers do not certify the leaves
  # past it, so the result is optimal_inexact without success. Were
  # DAQP's incumbent the optimum's leaf, nothing better would be found and
  # it would stay a success. Either way x is the optimum.
  case <- flip_case_238()
  p <- case$problem
  res <- solve_raw(p)
  raw <- attr(res, "daqp")
  wrong_leaf <- any(abs(raw$x[1:3] - case$optimum$x[1:3]) > 1e-6)
  expect_identical(
    list(
      success = res$success,
      inexact = res$status == "optimal_inexact",
      x = max(abs(res$x - case$optimum$x)) <= 1e-7,
      value = abs(res$value - case$optimum$value) <=
        1e-8 * abs(case$optimum$value),
      better = raw$resolve_better
    ),
    list(
      success = !wrong_leaf,
      inexact = wrong_leaf || res$status == "optimal_inexact",
      x = TRUE,
      value = TRUE,
      better = wrong_leaf
    )
  )
})

test_that("a leaf its multipliers certify solves no neighbour, and a better one is found", {
  # Made-up incumbents of DAQP's for min 1/2 |x|^2 + f'x with x1 and x2
  # binary in {0, 1} and x3 in [-5, 5], so that the re-solve runs (n_prox =
  # 1); the leaf of (b1, b2) has value (b1^2 + b2^2) / 2 + f1 b1 + f2 b2 -
  # 1/2, and lam_i = -(b_i + f_i). The incumbent's leaf moved by binary i
  # is at least its value less dec_i = lam_i step_i.
  # * certified: f = (0.3, 0.2, -1) on the leaf (0, 0), the optimum. Both
  #   dec_i are negative: nothing is solved.
  # * not better: f = (-0.3, 0.2, -1) on (0, 0), the optimum by 0.2 over
  #   (1, 0). dec_1 = 0.3 allows a better leaf: it is solved, and is not.
  # * certifies itself: f = (0.3, 0.2, -1) on (1, 0), 0.8 worse than
  #   (0, 0). Only dec_1 = 1.3 is positive: (0, 0) is solved, is better,
  #   and its own multipliers certify every leaf: a success.
  # * inexact: f = (0.3, -0.6, -1) on (1, 0). Both flips are solved; (0, 0)
  #   at -0.5 is the better, but its dec_2 = 0.6 leaves (0, 1), at -0.6,
  #   possible: optimal_inexact at (0, 0, 1), without success.
  # And the same as LPs, x3 in [-5, 5] at cost -1, so that x3 = 5 and the
  # leaf's value is f1 b1 + f2 b2 - 5, lam_i = -f_i. Inexact, the better of
  # the two flips is (1, 1) at -5.3, not (0, 0) at -5, and its dec_1 = 0.3
  # leaves (0, 1), at -5.6.
  run <- function(f, x, lp = FALSE) {
    p <- qp_problem(
      if (lp) NULL else diag(3),
      f,
      lower = c(0, 0, -5),
      upper = c(1, 1, 5)
    )
    p$binary <- 1:2
    res <- made_up_result(p, 1L, x = x, n_prox = 1L)
    raw <- attr(res, "daqp")
    list(
      res$status,
      res$success,
      res$x,
      raw$resolve_flips,
      raw$resolve_better,
      raw$resolve_bound <= 1
    )
  }
  out <- list(
    certified = run(c(0.3, 0.2, -1), c(0, 0, 1)),
    not_better = run(c(-0.3, 0.2, -1), c(0, 0, 1)),
    certifies_itself = run(c(0.3, 0.2, -1), c(1, 0, 1)),
    inexact = run(c(0.3, -0.6, -1), c(1, 0, 1)),
    lp_certified = run(c(0.3, 0.2, -1), c(0, 0, 5), lp = TRUE),
    lp_certifies_itself = run(c(0.3, 0.2, -1), c(1, 0, 5), lp = TRUE),
    lp_inexact = run(c(0.3, -0.6, -1), c(1, 0, 5), lp = TRUE)
  )
  # * one binary: min 1/2 |x|^2 - 0.3 x1 - x2 with x1 alone binary, on
  #   (1, 1), 0.2 worse than (0, 1). (0, 1)'s own dec_1 = 0.3 does not
  #   certify (1, 1), but with one binary the two leaves are every leaf:
  #   a success.
  one <- qp_problem(diag(2), c(-0.3, -1), lower = c(0, -5), upper = c(1, 5))
  one$binary <- 1L
  res <- made_up_result(one, 1L, x = c(1, 1), n_prox = 1L)
  raw <- attr(res, "daqp")
  out$one_binary <- list(
    res$status,
    res$success,
    res$x,
    raw$resolve_flips,
    raw$resolve_better,
    raw$resolve_bound <= 1
  )
  expect_identical(
    out,
    list(
      certified = list("optimal", TRUE, c(0, 0, 1), 0L, FALSE, TRUE),
      not_better = list("optimal", TRUE, c(0, 0, 1), 1L, FALSE, FALSE),
      certifies_itself = list("optimal", TRUE, c(0, 0, 1), 1L, TRUE, FALSE),
      inexact = list("optimal_inexact", FALSE, c(0, 0, 1), 2L, TRUE, FALSE),
      lp_certified = list("optimal", TRUE, c(0, 0, 5), 0L, FALSE, TRUE),
      lp_certifies_itself = list(
        "optimal",
        TRUE,
        c(0, 0, 5),
        1L,
        TRUE,
        FALSE
      ),
      lp_inexact = list(
        "optimal_inexact",
        FALSE,
        c(1, 1, 5),
        2L,
        TRUE,
        FALSE
      ),
      one_binary = list("optimal", TRUE, c(0, 1), 1L, TRUE, FALSE)
    )
  )
})

test_that("the leaf's bound is in the caller's units, at any scale", {
  # The LP of "not better" above, f = (-0.3, 0.2, -1) on (0, 0, 5): dec_1
  # = 0.3 over ZQP_BNB_TOL times the objective's terms there, 1e-8 * 5, is
  # 6e6. Its costs times 1e-6 are solved times 2^f_exp (D23), and the
  # multipliers with them; the bound, a ratio of the caller's values, is
  # the same.
  ratio <- function(s) {
    p <- qp_problem(
      NULL,
      c(-0.3, 0.2, -1) * s,
      lower = c(0, 0, -5),
      upper = c(1, 1, 5)
    )
    p$binary <- 1:2
    raw <- attr(made_up_result(p, 1L, x = c(0, 0, 5), n_prox = 1L), "daqp")
    c(f_exp = raw$f_exp > 0, near = abs(raw$resolve_bound / 6e6 - 1) < 1e-9)
  }
  expect_identical(
    list(unit = ratio(1), small = ratio(1e-6)),
    list(
      unit = c(f_exp = FALSE, near = TRUE),
      small = c(f_exp = TRUE, near = TRUE)
    )
  )
})

test_that("the one-flip check does not run off the proximal path or on a failed re-solve", {
  # Its raw fields are NA when the re-solve did not run (n_prox = 0) or
  # did not pass (the incumbent off its leaf's optimum by 0.25 in x3).
  p <- qp_problem(
    diag(3),
    c(0.3, 0.2, -1),
    lower = c(0, 0, -5),
    upper = c(1, 1, 5)
  )
  p$binary <- 1:2
  raw_of <- function(x, n_prox) {
    raw <- attr(made_up_result(p, 1L, x = x, n_prox = n_prox), "daqp")
    list(raw$resolve_bound, raw$resolve_flips, raw$resolve_better)
  }
  expect_identical(
    list(
      off_prox = raw_of(c(1, 0, 1), 0L),
      failed = raw_of(c(0, 0, 1.25), 1L)
    ),
    list(
      off_prox = list(NA_real_, NA_integer_, NA),
      failed = list(NA_real_, NA_integer_, NA)
    )
  )
})

test_that("a model solves the one-flip check warm as it does cold", {
  # zuqp#40's repro as a model, from unit costs, where the incumbent is
  # right, to costs 1e-2, where a neighbour is better, and back. Each warm
  # solve must be the cold one, and none a wrong success.
  p <- km_binary(diag(c(0, 1, 0)), s = 1, b3 = 1e7, box = TRUE)
  small <- updated(p, list(f = p$f * 1e-2))
  m <- model_binary(p)
  fields <- c("x", "value", "status", "success", "code")
  bad <- character()
  for (step in list(p, small, p, small)) {
    qp_update(m, f = step$f)
    warm <- qp_solve_model(m)
    cold <- solve_binary(step)
    ora <- enumerate_binaries(step, step$binary, leaf = km_leaf)
    if (!identical(warm[fields], cold[fields])) {
      bad <- c(bad, sprintf("warm is not cold at f1 = %g", step$f[1]))
    }
    bad <- c(bad, wrong_success(warm, ora, step))
  }
  expect_identical(
    list(bad = bad, status = warm$status),
    list(bad = character(), status = "optimal")
  )
})

test_that("the leaf's bound reads each binary's step, with sides {-1, 2}", {
  # zuqp#71: H = I, f = (0.5, -1.5, -1), x1 and x2 binary on {-1, 2}. The
  # leaf of (-1, 2) has x3 = 1 and multipliers lam = -(H x + f), 0.5 for
  # x1 at its lower side and -0.5 for x2 at its upper; each step is 3 in
  # size, so dec = (0.5 * 3, -0.5 * -3) and the bound 3. The objective's
  # terms at (-1, 2, 1) are 4.5 + 6 / 2 = 7.5, so the bound over the
  # tolerance is 3 / 7.5e-8 = 4e7: neither flip is certified, both are
  # solved and neither is better. Sides with u + l = u - l, {0, 1}, could
  # not tell the step from the sum.
  p <- qp_problem(
    diag(3),
    c(0.5, -1.5, -1),
    lower = c(-1, -1, -5),
    upper = c(2, 2, 5)
  )
  p$binary <- 1:2
  res <- made_up_result(p, 1L, x = c(-1, 2, 1), n_prox = 1L)
  raw <- attr(res, "daqp")
  expect_identical(
    list(
      res$status,
      res$x,
      abs(raw$resolve_bound / 4e7 - 1) < 1e-12,
      raw$resolve_flips,
      raw$resolve_better
    ),
    list("optimal", c(-1, 2, 1), TRUE, 2L, FALSE)
  )
})

test_that("a binary row second of two is fixed at its own side", {
  # zuqp#73: H = diag(1, 0), f = (-1, -1); rows x1 - x2 on [-5, 5] and x1
  # + x2 binary on {-1, 2}. At the made-up incumbent (0.5, 0.5) the binary
  # row is 1, nearer 2 (the first row, 0, is nearer -1): its leaf is x1 +
  # x2 = 2, solved at (0, 2) with value -2, below the incumbent's -0.875
  # by 1.125, over terms max(1.125, 2): the gap is 0.5625 and the result
  # is flagged, the one-flip check not run. At (0, 2) itself the gap is
  # rounding, the one flip certified by the leaf's bound. A real solve
  # reaches the enumerated optimum.
  p <- qp_problem(
    diag(c(1, 0)),
    c(-1, -1),
    A = rbind(c(1, -1), c(1, 1)),
    bl = c(-5, -1),
    bu = c(5, 2),
    lower = c(-5, -5),
    upper = c(5, 5)
  )
  p$binary_rows <- 2L
  run <- function(x) {
    res <- made_up_result(p, 1L, x = x, n_prox = 1L)
    raw <- attr(res, "daqp")
    # The leaf is solved on the proximal path, to about 3e-11 in x.
    list(
      status = res$status,
      x = round(res$x, 8),
      gap = round(raw$resolve_gap, 8),
      flips = raw$resolve_flips,
      better = raw$resolve_better
    )
  }
  ora <- enumerate_binaries(p, binary_rows = 2L, leaf = kkt_leaf)
  res <- solve_binary(p)
  expect_identical(
    list(
      off = run(c(0.5, 0.5)),
      at = run(c(0, 2)),
      wrong = wrong_success(res, ora, p)
    ),
    list(
      off = list(
        status = "optimal_inexact",
        x = c(0, 2),
        gap = 0.5625,
        flips = NA_integer_,
        better = NA
      ),
      at = list(
        status = "optimal",
        x = c(0, 2),
        gap = 0,
        flips = 0L,
        better = FALSE
      ),
      wrong = character()
    )
  )
})


test_that("a leaf one flip away that DAQP could not solve leaves the incumbent uncertified", {
  # zuqp#57: x1 binary with no curvature and cost -20; x2 to x6 in [-1,
  # 1], curved, cost -1, with rows x_j + 2 x1 <= 1. The made-up incumbent
  # x1 = 0, x_j = 1 (value -2.5) has its leaf solved at once; the leaf x1
  # = 1 needs every row active (x_j = -1, value -12.5, the optimum). With
  # iter_limit = 5 that leaf stops at the limit: nothing certifies the
  # incumbent, so it is optimal_inexact. With 8 the leaf is solved and
  # reported.
  k <- 5
  p <- qp_problem(
    diag(c(0, rep(1, k))),
    c(-20, rep(-1, k)),
    A = cbind(2, diag(k)),
    bl = rep(-Inf, k),
    bu = rep(1, k),
    lower = c(0, rep(-1, k)),
    upper = c(1, rep(1, k))
  )
  p$binary <- 1L
  at <- function(limit) {
    res <- made_up_result(
      p,
      1L,
      x = c(0, rep(1, k)),
      n_prox = 1L,
      settings = qp_settings(iter_limit = limit)
    )
    raw <- attr(res, "daqp")
    list(
      res$status,
      res$success,
      round(res$x, 9),
      raw$resolve_flips,
      raw$resolve_better
    )
  }
  expect_identical(
    list(limit = at(5L), solved = at(8L)),
    list(
      limit = list("optimal_inexact", FALSE, c(0, rep(1, k)), 1L, FALSE),
      solved = list("optimal", TRUE, c(1, rep(-1, k)), 1L, TRUE)
    )
  )
})

test_that("an open leaf DAQP called unbounded is solved, and the better leaf found", {
  # zuqp#56 and zuqp#57, the review's case: H = diag(0, 1), f = (-0.3,
  # 0), x1 binary on {0, 1}, x2 in [-3, 3], the made-up incumbent (0, 0).
  # Its neighbour, x1 fixed at 1, was DAQP's unbounded, and the wrong
  # incumbent a success. That leaf is the optimum, (1, 0), value -0.3, and
  # with one binary every leaf has been solved.
  p <- qp_problem(diag(c(0, 1)), c(-0.3, 0), lower = c(0, -3), upper = c(1, 3))
  p$binary <- 1L
  res <- made_up_result(p, 1L, x = c(0, 0), n_prox = 2L)
  raw <- attr(res, "daqp")
  expect_identical(
    list(res$status, res$success, round(res$x, 9), raw$resolve_better),
    list("optimal", TRUE, c(1, 0), TRUE)
  )
})

test_that("S1 case 57 stays a success: a far worse leaf is no better, checked or not", {
  # zuqp#57: of the two leaves one flip away from the incumbent, the
  # optimum, one stops on the proximal path with a KKT residual between
  # 1e-8 and 1e-4. It passes D23's own check and is worse than the
  # incumbent by far more than that residual could move its value, so it
  # is not better, and the result keeps its success. The oracle is
  # enumeration over leaves certified in base R.
  p <- flip_case_57()
  res <- solve_raw(p)
  raw <- attr(res, "daqp")
  ora <- enumerate_binaries(p, p$binary, leaf = certified_leaf)
  expect_identical(
    list(
      success = res$success,
      flips = raw$resolve_flips,
      better = raw$resolve_better,
      x = max(abs(res$x - ora$x)) <= 1e-7,
      value = abs(res$value - ora$value) <= 1e-8 * abs(ora$value)
    ),
    list(success = TRUE, flips = 2L, better = FALSE, x = TRUE, value = TRUE)
  )
})
