# Branch and bound on DAQP's proximal path (D18 as amended, zuqp#35 and
# #37). DAQP branches on a problem it regularises with fixed weights, so its
# incumbent is that problem's optimum, not the caller's: biased by the unit
# weight of a direction with no finite bound (#35), and solved past
# primal_tol through the tiny weight of a wide box (#37). zuqp re-solves the
# incumbent's leaf, every binary fixed at its side, as a continuous problem
# with D23's check, and regularises a binary with no curvature exactly. The
# oracles are enumeration with leaves worked out by hand (km_leaf()) or
# solved by quadprog (indicator_leaf()), and made-up outcomes whose leaf is
# known. Each loop collects what differs and asserts once.

test_that("Klee-Minty with a binary is never a wrong success, at any scale or bound", {
  # zuqp#35's repro (H = diag(0, 1, 0)), the binary in H's range
  # (diag(1, 0, 0)) and the MILP, at small costs with b3 = 125 and at unit
  # costs with wide sides, and at costs 1e-2 with b3 = 1e7 (zuqp#40); and
  # zuqp#37's, with x3 boxed by b3 as well. A
  # success must be the enumerated optimum and feasible; anything else must
  # say it is not a success. At unit costs and b3 = 125 every one is.
  modes <- list(
    singular = diag(c(0, 1, 0)),
    range = diag(c(1, 0, 0)),
    lp = NULL
  )
  configs <- c(
    lapply(c(1, 1e-2, 1e-4, 1e-6, 1e-7), function(s) c(s = s, b3 = 125)),
    lapply(c(1e5, 1e6, 1e7), function(b3) c(s = 1, b3 = b3)),
    # zuqp#40: boxed, DAQP's incumbent is x1 = 1 on macOS arm64, whose
    # leaf passes.
    list(c(s = 1e-2, b3 = 1e7))
  )
  if (under_gctorture()) {
    configs <- configs[c(1, 3, 8)]
  }
  bad <- character()
  for (mode in names(modes)) {
    for (cfg in configs) {
      for (box in c(FALSE, TRUE)) {
        p <- km_binary(modes[[mode]], cfg[["s"]], cfg[["b3"]], box)
        ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
        res <- solve_binary(p)
        d <- wrong_success(res, ora, p)
        if (cfg[["s"]] == 1 && cfg[["b3"]] == 125 && !isTRUE(res$success)) {
          d <- c(d, sprintf("status %s", res$status))
        }
        if (length(d)) {
          bad <- c(
            bad,
            sprintf(
              "%s s = %g b3 = %g%s: %s",
              mode,
              cfg[["s"]],
              cfg[["b3"]],
              if (box) " boxed" else "",
              toString(d)
            )
          )
        }
      }
    }
  }
  expect_identical(bad, character())
})

test_that("indicators with no curvature reach the enumerated optimum at every scale", {
  # H's null space is the binaries' (indicator_miqp()): exact
  # regularisation makes H positive definite, so the branch and bound is
  # exact, and each solve is the optimum by enumeration with quadprog
  # leaves, to 1e-8 of its own size, at costs from 1 to 1e-6.
  scales <- c(1, 1e-2, 1e-4, 1e-6)
  k <- if (under_gctorture()) 1 else 6
  withr::local_seed(24)
  bad <- character()
  for (s in scales) {
    for (j in seq_len(k)) {
      p <- indicator_miqp(n = 6, nb = 3, r = 3, s = s)
      ora <- enumerate_binaries(p, p$binary, leaf = indicator_leaf)
      res <- solve_binary(p)
      d <- wrong_success(res, ora, p)
      if (!isTRUE(res$success)) {
        d <- c(d, sprintf("status %s", res$status))
      }
      if (length(d)) {
        bad <- c(bad, sprintf("s = %g, problem %d: %s", s, j, toString(d)))
      }
    }
  }
  expect_identical(bad, character())
})

test_that("the incumbent's leaf is re-solved, and its point reported", {
  # Made-up incumbents of DAQP's for min 1/2 |x|^2 - 0.3 x1 - x2, x1 in
  # {0, 1}, x2 in [-5, 5]: the leaf of x1 = 0 is x2 = 1, value -0.5, the
  # optimum. An incumbent on that leaf but off its optimum by d in x2 is
  # re-solved, and the re-solve's point is reported; its value is the
  # better by d^2 / 2, over the objective's terms at the worse point,
  # 1.5 + 2 d + d^2 / 2 here (|f_j x_j| and |H_ij x_i x_j| / 2). Past 1e-8
  # that is optimal_inexact without success; exit flag 4 is a success
  # (D18) when the re-solve agrees. Off the proximal path (n_prox = 0), for
  # a limit's incumbent (feasible) and for an exit flag that has no point
  # there is no re-solve.
  p <- qp_problem(diag(2), c(-0.3, -1), lower = c(0, -5), upper = c(1, 5))
  p$binary <- 1L
  made <- function(x, code = 1L, n_prox = 1L) {
    made_up_result(p, code, x = x, n_prox = n_prox)
  }
  gap <- function(d) 0.5 * d^2 / (1.5 + 2 * d + 0.5 * d^2)
  # d at which gap(d) is 1e-8 times g, by the quadratic formula.
  d_at <- function(g) {
    t <- 1e-8 * g
    a <- 0.5 - 0.5 * t
    (2 * t + sqrt(4 * t^2 + 4 * a * 1.5 * t)) / (2 * a)
  }
  out <- list()
  for (name in c("below", "above")) {
    d <- d_at(if (name == "below") 1 - 1e-6 else 1 + 1e-6)
    res <- made(c(0, 1 + d))
    raw <- attr(res, "daqp")
    out[[name]] <- list(
      res$status,
      res$success,
      res$code,
      res$x,
      res$value,
      abs(raw$resolve_gap / gap(d) - 1) < 1e-6
    )
  }
  res <- made(c(0, 1 + 1e-5), code = 4L)
  out$flag4 <- list(res$status, res$success, res$x)
  res <- made(c(0, 1.25), code = 4L)
  out$flag4_off <- list(res$status, res$success, res$x)
  res <- made(c(0, 1.25), n_prox = 0L)
  out$no_prox <- list(
    res$status,
    res$success,
    res$x,
    attr(res, "daqp")$resolve_code
  )
  res <- made(c(0, 1.25), code = 5L)
  out$feasible <- list(
    res$status,
    res$success,
    res$x,
    attr(res, "daqp")$resolve_code
  )
  expect_identical(
    out,
    list(
      below = list("optimal", TRUE, 1L, c(0, 1), -0.5, TRUE),
      above = list("optimal_inexact", FALSE, 1L, c(0, 1), -0.5, TRUE),
      flag4 = list("optimal_inexact", TRUE, c(0, 1)),
      flag4_off = list("optimal_inexact", FALSE, c(0, 1)),
      no_prox = list("optimal", TRUE, c(0, 1.25), NA_integer_),
      feasible = list("feasible", FALSE, c(0, 1.25), NA_integer_)
    )
  )
})

test_that("an incumbent whose leaf fails the re-solve keeps its point, without success", {
  # The leaf of x1 = 0 infeasible (x1 + x2 >= 2 with x2 <= 1): the re-solve
  # is infeasible. And Klee-Minty with H = diag(1, 0, 0) at costs 1e-7,
  # whose leaf D23's check flags (test-small-costs.R): the re-solve's
  # point is no certificate. Both are optimal_inexact with DAQP's point and
  # code, and no success; the nearer side of a binary is the one fixed,
  # here 0 for x1 = 0.4.
  p <- qp_problem(
    diag(2),
    c(-1, -1),
    A = matrix(1, 1, 2),
    bl = 2,
    bu = Inf,
    lower = c(0, -1),
    upper = c(1, 1)
  )
  p$binary <- 1L
  infeasible <- made_up_result(p, 1L, x = c(0.4, 1), n_prox = 1L)
  # zuqp#42's eta relative to the leaf's costs solves that leaf now, so
  # the test sets DAQP's absolute 1e-6 itself, to keep the failed re-solve.
  km <- km_binary(diag(c(1, 0, 0)), s = 1e-7)
  flagged <- made_up_result(
    km,
    1L,
    x = c(0, 0, 125),
    n_prox = 2L,
    settings = qp_settings(eta_prox = 1e-6)
  )
  expect_identical(
    list(
      infeasible = list(
        infeasible$status,
        infeasible$success,
        infeasible$x,
        attr(infeasible, "daqp")$resolve_code
      ),
      flagged = list(
        flagged$status,
        flagged$success,
        flagged$code,
        flagged$x,
        attr(flagged, "daqp")$resolve_code
      )
    ),
    list(
      infeasible = list("optimal_inexact", FALSE, c(0.4, 1), -1L),
      flagged = list("optimal_inexact", FALSE, 1L, c(0, 0, 125), 1L)
    )
  )
})

test_that("a re-solved leaf less stationary than 1e-8 is no success", {
  # zuqp#40: two MIQPs of the expert's sweep at costs times 1e-6, against
  # their enumerated optima (inaccurate_leaf_cases()). The re-solve of the
  # incumbent's leaf took the proximal path and stopped with rho of 6.4e-8
  # (case 194) and 3.4e-7 (case 68), which passed D23's 1e-4, and its point
  # was reported with success, 16% and 96% of the value off. The re-solve's
  # point is the one reported and its gap is compared at 1e-8, so its leaf
  # must meet D23's check at 1e-8 too. A success must be the optimum;
  # without one the result claims nothing.
  out <- list()
  for (name in names(inaccurate_leaf_cases())) {
    case <- inaccurate_leaf_cases()[[name]]
    res <- solve_raw(case$problem)
    out[[name]] <- list(
      resolved = !is.na(attr(res, "daqp")$resolve_code),
      wrong = wrong_success(res, case$optimum, case$problem)
    )
  }
  expect_identical(
    out,
    list(
      j194 = list(resolved = TRUE, wrong = character()),
      j68 = list(resolved = TRUE, wrong = character())
    )
  )
})

test_that("a binary row is fixed at the incumbent's nearer side", {
  # x1 + x2 in {0, 2} (a binary row), min 1/2 |x|^2 - x1 - 0.5 x2. On
  # x1 + x2 = 2 the multipliers give x1 - 1 = x2 - 0.5, so the leaf is
  # (1.25, 0.75), value -0.5625; on x1 + x2 = 0 it is (0.25, -0.25), value
  # -0.0625. A made-up incumbent with x1 + x2 = 1.9, off the row's sides and
  # below the leaf's value, is nearer 2: that leaf is re-solved and its
  # point reported. Its value is no better than DAQP's, so the result is
  # DAQP's optimal.
  p <- qp_problem(
    diag(2),
    c(-1, -0.5),
    A = matrix(1, 1, 2),
    bl = 0,
    bu = 2,
    lower = -5,
    upper = 5
  )
  p$binary_rows <- 1L
  res <- made_up_result(p, 1L, x = c(1.1, 0.8), n_prox = 1L)
  expect_identical(
    list(res$status, res$success, round(res$x, 12), round(res$value, 12)),
    list("optimal", TRUE, c(1.25, 0.75), -0.5625)
  )
})

test_that("a model updated to a case the re-solve flags keeps its warm start", {
  # zuqp#35's repro as a model: optimal at unit costs, then f updated to
  # costs 1e-4, where DAQP's incumbent was 0.28 of the optimum with
  # success. The warm solve must be the cold one and no wrong success. The
  # re-solve runs in a workspace of its own (ctest/zqp-test.c checks that
  # the model's is untouched, to the bit), so back at unit costs the model
  # solves warm: the enumerated optimum, the cold solve's value, in no more
  # iterations than the cold solve.
  p <- km_binary(diag(c(0, 1, 0)))
  small <- updated(p, list(f = p$f * 1e-4))
  m <- model_binary(p)
  bad <- character()
  first <- qp_solve_model(m)
  ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
  if (
    !identical(first$status, "optimal") ||
      length(wrong_success(first, ora, p))
  ) {
    bad <- c(bad, sprintf("unit costs: %s", first$status))
  }
  qp_update(m, f = small$f)
  warm <- qp_solve_model(m)
  cold <- solve_binary(small)
  ora_small <- enumerate_binaries(small, small$binary, leaf = km_leaf)
  bad <- c(bad, wrong_success(warm, ora_small, small))
  fields <- c("x", "value", "status", "success", "code")
  if (!identical(warm[fields], cold[fields])) {
    bad <- c(bad, "the warm solve at 1e-4 is not the cold one")
  }
  qp_update(m, f = p$f)
  back <- qp_solve_model(m)
  cold_back <- solve_binary(p)
  d <- wrong_success(back, ora, p)
  if (
    !identical(back$status, "optimal") ||
      length(d) ||
      rel_err(back$value, cold_back$value) > 1e-8 ||
      back$iterations > cold_back$iterations
  ) {
    bad <- c(
      bad,
      sprintf("back at unit costs: %s %s", back$status, toString(d))
    )
  }
  expect_identical(
    list(bad = bad, flagged = warm$success),
    list(bad = character(), flagged = FALSE)
  )
})

test_that("exact regularisation is what DAQP receives, and only for binaries with no curvature", {
  # A binary whose row of H is zero takes delta = the largest diagonal entry
  # of H, 4 here, on its diagonal, and f_i - delta (l_i + u_i) / 2, so that
  # DAQP minimises the objective plus delta/2 (x_i - l_i)(x_i - u_i), which
  # is 0 at both sides; DAQP's objective is then the caller's less delta l_i
  # u_i / 2 summed, the constant that term leaves, and DAQP is given that
  # constant as its fval_offset (zuqp#58), not a moved fval_bound; DAQP is
  # given no fval_bound at all, as zuqp checks the caller's (zuqp#59).
  # Binary 1 in {-1, 3} has a zero row;
  # binary 2 has curvature; variable 3 has a zero row and is not binary;
  # binary 4 in {0, 1} has a zero row, so its constant is 0.
  H <- matrix(0, 4, 4)
  H[2, 2] <- 4
  H[2, 3] <- H[3, 2] <- 0
  p <- qp_problem(
    H,
    c(1, 2, 3, 4),
    lower = c(-1, 0, -5, 0),
    upper = c(3, 1, 5, 1)
  )
  p$binary <- c(1L, 2L, 4L)
  v <- daqp_view(p, qp_settings(fval_bound = 10))
  # Without binaries, with H = NULL and with H = 0 nothing changes; a
  # binary with a tiny curvature is not regularised, and the others are.
  none <- p
  none$binary <- NULL
  tiny <- p
  tiny$H[1, 1] <- 1e-300
  tv <- daqp_view(tiny, qp_settings(fval_bound = 10))
  lp <- p
  lp$H <- NULL
  zero <- p
  zero$H <- matrix(0, 4, 4)
  same <- function(q) {
    w <- daqp_view(q, qp_settings(fval_bound = 10))
    identical(w$H, if (is.null(q$H)) NULL else as.vector(q$H)) &&
      identical(w$f, q$f) &&
      identical(w$settings$fval_bound, Inf) &&
      identical(w$fval_offset, 0)
  }
  expect_identical(
    list(
      H = matrix(v$H, 4),
      f = v$f,
      fval_bound = v$settings$fval_bound,
      fval_offset = v$fval_offset,
      tiny = list(
        matrix(tv$H, 4),
        tv$f,
        tv$settings$fval_bound,
        tv$fval_offset
      ),
      unchanged = c(none = same(none), lp = same(lp), zero = same(zero))
    ),
    list(
      H = diag(c(4, 4, 0, 4)),
      f = c(1 - 4 * (-1 + 3) / 2, 2, 3, 4 - 4 * (0 + 1) / 2),
      fval_bound = Inf,
      fval_offset = 4 * (-1) * 3 / 2,
      tiny = list(diag(c(1e-300, 4, 0, 4)), c(1, 2, 3, 2), Inf, 4 * 0 * 1 / 2),
      unchanged = c(none = TRUE, lp = TRUE, zero = TRUE)
    )
  )
})

test_that("exact regularisation keeps the caller's objective, fval_bound and model updates", {
  # Indicators in {-1, 2}, so each regularised binary leaves the constant
  # delta (-1)(2) / 2: value is the caller's objective, at the enumerated
  # optimum; fval_bound just above the optimum keeps it and just below
  # makes the problem infeasible, as the caller's bound says. A model
  # follows updates of f, of the binaries' sides and of H (doubled, which
  # doubles delta; then with curvature on the first binary, which is then
  # not regularised), each against enumeration and the cold solve.
  withr::local_seed(7)
  p <- indicator_miqp(n = 5, nb = 2, r = 2)
  p$lower[1:2] <- -1
  p$upper[1:2] <- 2
  p$bl <- p$bl - 10
  p$bu <- p$bu + 10
  ora <- enumerate_binaries(p, p$binary, leaf = indicator_leaf)
  res <- solve_binary(p)
  margin <- 1e-3 * max(1, abs(ora$value))
  above <- solve_binary(p, qp_settings(fval_bound = ora$value + margin))
  below <- solve_binary(p, qp_settings(fval_bound = ora$value - margin))
  bad <- c(
    wrong_success(res, ora, p),
    if (!isTRUE(res$success)) sprintf("status %s", res$status),
    wrong_success(above, ora, p),
    if (!isTRUE(above$success)) sprintf("above: status %s", above$status),
    if (!identical(below$status, "infeasible")) {
      sprintf("below: status %s", below$status)
    }
  )
  m <- model_binary(p)
  changes <- list(
    list(f = 5 * stats::rnorm(5)),
    list(lower = c(-2, 0, p$lower[3:5]), upper = c(1, 3, p$upper[3:5])),
    list(f = 5 * stats::rnorm(5), lower = c(0, -1, p$lower[3:5])),
    list(H = 2 * p$H),
    list(H = p$H + diag(c(1, 0, 0, 0, 0)))
  )
  for (j in seq_along(changes)) {
    update_with(m, changes[[j]])
    p <- updated(p, changes[[j]])
    ora <- enumerate_binaries(p, p$binary, leaf = indicator_leaf)
    warm <- qp_solve_model(m)
    cold <- solve_binary(p)
    d <- c(
      wrong_success(warm, ora, p),
      if (!isTRUE(warm$success)) sprintf("status %s", warm$status),
      if (
        !identical(warm$status, cold$status) ||
          rel_err(warm$value, cold$value) > 1e-8
      ) {
        "not the cold solve"
      }
    )
    if (length(d)) bad <- c(bad, sprintf("update %d: %s", j, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("the leaf of a binary that H does not curve is solved", {
  # zuqp#56: x1 binary on {0, 1} with no curvature and cost -0.3, x2
  # curved, x3 free in [-1, 1] with neither: the optimum is x1 = 1, x2 =
  # 0, value -0.3. The re-solve fixes x1 at 1, the shape DAQP v0.12.1
  # called unbounded, so the right incumbent lost its success.
  p <- qp_problem(
    diag(c(0, 1, 0)),
    c(-0.3, 0, 0),
    lower = c(0, -1, -1),
    upper = c(1, 1, 1)
  )
  p$binary <- 1L
  r <- solve_raw(p)
  expect_identical(
    list(
      r$status,
      r$success,
      round(r$x[1:2], 9),
      r$value,
      attr(r, "daqp")$resolve_code
    ),
    list("optimal", TRUE, c(1, 0), -0.3, 1L)
  )
})

test_that("an optimum at the origin is certified, whatever the re-solve's rounding", {
  # zuqp#69: min -5 x1 + c x2 s.t. x1 - 10 x2 <= 0, x1 in [0, 10], x2
  # binary: x2 = 0 forces x1 = 0, and x2 = 1 costs c - 50 > 0 for c = 100
  # and 60, so the optimum is (0, 0), value 0. Every term is 0 there, and
  # the gap was the re-solve's rounding over its own terms: 1 or -1 by its
  # sign, so one of the two lost its success.
  at <- function(c) {
    r <- qp_solve(
      NULL,
      c(-5, c),
      matrix(c(1, -10), 1),
      -Inf,
      0,
      c(0, 0),
      c(10, 1),
      binary = 2
    )
    list(r$status, r$success, round(r$x, 9), round(r$value, 9))
  }
  want <- list("optimal", TRUE, c(0, 0), 0)
  expect_identical(list(at(100), at(60)), list(want, want))
})

test_that("rel_subopt is relative to the caller's objective under exact regularisation", {
  # zuqp#58: under exact regularisation DAQP's objective is the caller's
  # less the constant the regularisation leaves, sum(delta l u / 2), 0 only
  # for sides {0, 1}. DAQP prunes with rel_subopt times its own |J|, so
  # with other sides it accepted incumbents past the caller's allowance,
  # rel_subopt times the incumbent's |J|. The review's two cases: sides
  # {1, 2} (optimum -0.2, 0.1 was returned) and a knapsack on {100, 101}
  # (optimum -6.3, -2.7 was returned).
  within <- function(res, opt, rel) {
    isTRUE(res$success) &&
      res$value - opt <= rel * abs(res$value) + 1e-9 * max(1, abs(opt))
  }
  one <- qp_solve(
    diag(c(0, 0, 1)),
    c(0.2, -0.3, 0),
    matrix(c(-0.9, 0.9, 0.1), 1),
    bl = -Inf,
    bu = 0.8,
    lower = c(1, 1, -3),
    upper = c(2, 2, 3),
    binary = 1:2,
    settings = qp_settings(rel_subopt = 0.2)
  )
  knap <- qp_solve(
    diag(c(1, 0, 0, 0, 0)),
    c(2, -1.2, -4.8, 4, 2),
    matrix(c(0, 5, 2, 3, 3), 1),
    -Inf,
    1306,
    c(-1, rep(100, 4)),
    c(1, rep(101, 4)),
    binary = 2:5,
    settings = qp_settings(rel_subopt = 0.01)
  )
  expect_identical(
    list(one = within(one, -0.2, 0.2), knap = within(knap, -6.3, 0.01)),
    list(one = TRUE, knap = TRUE)
  )
})

test_that("exact regularisation keeps a binary's cost at extreme scales", {
  # zuqp#68: delta is H's largest diagonal entry, and the linear part
  # delta (l + u) / 2 went into f, where it swallowed the binary's own cost
  # once delta was about 2^53 times it: diag(1e17, 0) lost f_2 = -1, and
  # sides near 1e5 lost a cost of 1. In a one-shot solve delta is now
  # capped at 2^26 |f_j| / |(l_j + u_j) / 2|, and the binary is not
  # regularised when the cap is below 1e-8. Each against the optimum by
  # hand.
  big <- qp_solve(
    diag(c(1e17, 0)),
    c(0, -1),
    lower = c(-1, 0),
    upper = c(1, 1),
    binary = 2
  )
  far <- qp_solve(
    diag(c(1e12, 0)),
    c(0, 1),
    lower = c(-1, 1e5),
    upper = c(1, 1e5 + 1),
    binary = 2
  )
  expect_identical(
    list(big = list(big$success, big$x), far = list(far$success, far$x)),
    list(big = list(TRUE, c(0, 1)), far = list(TRUE, c(0, 1e5)))
  )
})
