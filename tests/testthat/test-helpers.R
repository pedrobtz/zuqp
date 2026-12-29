# The helpers other tests trust: a kkt_residuals() that returned zeros would
# turn every KKT check into a pass, so it is checked on points whose
# residuals are known.

test_that("kkt_residuals() is zero at a KKT point worked out by hand", {
  # min 1/2 |x|^2 - 2 x1 - 2 x2 s.t. x1 + x2 <= 1, x1 >= 0.75: x = (0.75,
  # 0.25), the row's dual 1.75 and the bound's -0.5 (H x + f + duals[1:2] +
  # t(A) duals[3] = (0.75 - 2 - 0.5 + 1.75, 0.25 - 2 + 1.75) = 0).
  p <- qp_problem(
    diag(2),
    c(-2, -2),
    A = matrix(1, 1, 2),
    bu = 1,
    lower = c(0.75, -Inf)
  )
  k <- kkt_residuals(p, c(0.75, 0.25), c(-0.5, 0, 1.75))
  expect_identical(
    k,
    list(stationarity = 0, infeasibility = 0, complementarity = 0)
  )
})

test_that("kkt_residuals() sees each condition broken", {
  p <- qp_problem(
    diag(2),
    c(-2, -2),
    A = matrix(1, 1, 2),
    bu = 1,
    lower = c(0.75, -Inf)
  )
  x <- c(0.75, 0.25)
  duals <- c(-0.5, 0, 1.75)
  # A dual of the wrong sign breaks stationarity.
  k <- kkt_residuals(p, x, c(0.5, 0, 1.75))
  expect_gt(k$stationarity, 0.1)
  # A point below its bound is infeasible: x1 = 0.5 < 0.75, by 0.25 over the
  # scale 1.
  k <- kkt_residuals(p, c(0.5, 0.25), duals)
  expect_equal(k$infeasibility, 0.25)
  # A dual on a constraint the point is not on breaks complementarity.
  k <- kkt_residuals(p, c(0.75, 0), c(-0.5, 0, 1.75))
  expect_gt(k$complementarity, 0.1)
  # And on a side that is infinite, it is Inf.
  k <- kkt_residuals(p, x, c(-0.5, -0.1, 1.75))
  expect_identical(k$complementarity, Inf)
  # expect_kkt() compares the same residuals with its tolerances.
  res <- list(x = x, duals = duals, success = TRUE)
  expect_identical(expect_kkt(p, res), kkt_residuals(p, x, duals))
})

test_that("stationarity() is H x + f + the duals' terms", {
  p <- qp_problem(diag(2), c(-2, -2), A = matrix(1, 1, 2))
  res <- list(x = c(1, 2), duals = c(0.5, -1, 3))
  expect_identical(stationarity(p, res), c(1 - 2 + 0.5 + 3, 2 - 2 - 1 + 3))
  p$A <- NULL
  res$duals <- c(0.5, -1)
  expect_identical(stationarity(p, res), c(-0.5, -1))
})

test_that("quadprog_kkt() is zero at ?solve.QP's solution, worked out by hand", {
  # x = (10, 22, 44) / 21 with the second and third columns active:
  # D x - d = A[, 2:3] lambda gives lambda = (5, 44) / 21.
  qp <- quadprog_example()
  sol <- list(solution = c(10, 22, 44) / 21, Lagrangian = c(0, 5, 44) / 21)
  k <- quadprog_kkt(qp, sol)
  expect_lte(k$stationarity, 1e-15)
  expect_lte(k$infeasibility, 1e-15)
  expect_lte(k$complementarity, 1e-15)
  expect_identical(k$sign, 0)
  expect_identical(k$equality, 0)
})

test_that("quadprog_kkt() sees each condition broken", {
  qp <- quadprog_example()
  x <- c(10, 22, 44) / 21
  lam <- c(0, 5, 44) / 21
  # A multiplier off by 0.1 breaks stationarity.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = lam + c(0, 0.1, 0)))
  expect_gt(k$stationarity, 0.01)
  # x3 lowered by 1 breaks the third column, -2 x2 + x3 >= 0.
  k <- quadprog_kkt(qp, list(solution = x - c(0, 0, 1), Lagrangian = lam))
  expect_gt(k$infeasibility, 0.01)
  # A multiplier on a column with slack breaks complementarity.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(5, 5 / 21, 44 / 21)))
  expect_gt(k$complementarity, 0.01)
  # A negative inequality multiplier is seen.
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(-0.5, 5, 44) / 21))
  expect_lt(k$sign, -0.01)
  # Equalities: the second column as one, its multiplier's size is checked,
  # either sign passing.
  qp$Amat <- qp$Amat[, c(2, 1, 3)]
  qp$bvec <- qp$bvec[c(2, 1, 3)]
  qp$meq <- 1
  for (s in c(1, -1)) {
    k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(s * 5, 0, 44) / 21))
    expect_lte(k$equality, 1e-15)
    expect_lte(k$stationarity, 1e-15)
  }
  k <- quadprog_kkt(qp, list(solution = x, Lagrangian = c(6, 0, 44) / 21))
  expect_gt(k$equality, 0.01)
  # An equality off its side is infeasible.
  k <- quadprog_kkt(
    qp,
    list(solution = x + c(0, 1, 0), Lagrangian = c(5, 0, 44) / 21)
  )
  expect_gt(k$infeasibility, 0.01)
})

test_that("make_infeasible() makes problems solve.QP() calls inconsistent", {
  skip_if_not_installed("quadprog")
  withr::local_seed(3)
  for (equality in c(FALSE, TRUE)) {
    qp <- random_quadprog(5, 4, n_eq = 1)
    expect_no_error(call_quadprog(quadprog::solve.QP, qp))
    bad <- make_infeasible(qp, equality = equality)
    expect_identical(ncol(bad$Amat), ncol(qp$Amat) + 2L)
    expect_equal(bad$meq, qp$meq + 2 * equality)
    expect_error(call_quadprog(quadprog::solve.QP, bad), "inconsistent")
  }
})

test_that("random_quadprog() is feasible at x0, with its equalities first", {
  withr::local_seed(4)
  qp <- random_quadprog(6, 5, n_eq = 2)
  slack <- as.vector(crossprod(qp$Amat, qp$x0)) - qp$bvec
  expect_identical(qp$meq, 2L)
  expect_lte(max(abs(slack[1:2])), 1e-12)
  expect_gte(min(slack[-(1:2)]), 0)
})

test_that("updated() replaces what an update gives and keeps the rest", {
  # A wrong updated() would hand the cold oracle the problem the model was
  # not given, which an update a model ignored would then match.
  p <- qp_problem(diag(2), c(1, 1), A = matrix(1, 1, 2), bl = 0, lower = 0)
  q <- updated(p, list(f = c(2, 3), bu = 4, upper = c(1, 1)))
  expect_identical(q$f, c(2, 3))
  expect_identical(q$bu, 4)
  expect_identical(q$upper, c(1, 1))
  expect_identical(q[c("H", "A", "bl", "lower")], p[c("H", "A", "bl", "lower")])
  expect_identical(updated(p, list()), p)
})

test_that("warm_cold_diff() is empty for equal solves and names each difference", {
  p <- qp_problem(diag(2), c(-1, -1), lower = c(0, 0), upper = c(0.5, 2))
  cold <- qp_solve(p$H, p$f, lower = p$lower, upper = p$upper)
  expect_identical(warm_cold_diff(p, cold, cold), character())
  off <- cold
  off$x <- cold$x + c(0, 1e-6)
  expect_match(warm_cold_diff(p, off, cold), "^x off", all = FALSE)
  off <- cold
  off$value <- cold$value + 1e-6
  expect_match(warm_cold_diff(p, off, cold), "^value off", all = FALSE)
  off <- cold
  off$duals <- cold$duals + c(1e-3, 0)
  d <- warm_cold_diff(p, off, cold)
  expect_match(d, "^duals off", all = FALSE)
  expect_match(d, "^KKT: stationarity", all = FALSE)
  off <- cold
  off$status <- "iteration_limit"
  off$success <- FALSE
  off$x <- c(NA_real_, NA_real_)
  d <- warm_cold_diff(p, off, cold)
  expect_match(d, "^status iteration_limit, cold optimal", all = FALSE)
  expect_match(d, "^success FALSE, cold TRUE", all = FALSE)
  expect_match(d, "^one has a point", all = FALSE)
  # The warm solution's own KKT residuals are checked, not only the
  # comparison: the same wrong point in both is still caught.
  bad <- cold
  bad$x <- c(0.5, 3)
  expect_match(warm_cold_diff(p, bad, bad), "^KKT", all = FALSE)
})

test_that("random_update() keeps x0 feasible, infinite sides infinite and equalities", {
  withr::local_seed(9)
  p <- random_convex_qp(6, 5, n_eq = 2)
  eq <- p$bl == p$bu
  for (kind in c("f", "bounds", "rows", "H", "A")) {
    q <- updated(p, random_update(p, kind))
    rows <- as.vector(q$A %*% q$x0)
    expect_true(all(q$lower <= q$x0 & q$x0 <= q$upper), label = kind)
    expect_true(all(q$bl - 1e-12 <= rows & rows <= q$bu + 1e-12), label = kind)
    expect_identical(q$bl == q$bu, eq, label = kind)
    expect_identical(is.infinite(q$lower), is.infinite(p$lower), label = kind)
    expect_identical(is.infinite(q$bu), is.infinite(p$bu), label = kind)
    expect_identical(isSymmetric(q$H), TRUE, label = kind)
    expect_gt(min(eigen(q$H, symmetric = TRUE, only.values = TRUE)$values), 0)
    changed <- vapply(names(p), function(x) !identical(p[[x]], q[[x]]), TRUE)
    expect_identical(
      sort(names(p)[changed]),
      sort(switch(
        kind,
        f = "f",
        bounds = c("lower", "upper"),
        rows = c("bl", "bu"),
        H = "H",
        A = c("A", "bl", "bu")
      )),
      label = kind
    )
  }
})

test_that("inner_oracle() gives the closed form of a separable problem", {
  # With a diagonal H each coordinate is soft-thresholded, then clipped:
  # b_j = clip(sign(g_j) max(|g_j| - lasso_j, 0) / (h_j + ridge_j), lo, hi).
  h <- c(2, 1, 4, 0.5)
  g <- c(3, -0.5, -6, 1)
  lasso <- c(1, 1, 0.5, 0)
  ridge <- c(0, 0.5, 0, 0.5)
  lo <- c(-Inf, -1, -1, 0)
  hi <- c(0.75, Inf, Inf, Inf)
  want <- sign(g) * pmax(abs(g) - lasso, 0) / (h + ridge)
  want <- pmin(pmax(want, lo), hi)
  ora <- inner_oracle(diag(h), g, lasso, ridge, lo, hi)
  expect_identical(
    list(err = max(abs(ora$beta - want)) < 1e-14, want = want),
    list(err = TRUE, want = c(0.75, 0, -1, 1))
  )
})

test_that("inner_split() is the inner problem: the same objective and box", {
  withr::local_seed(29)
  case <- inner_cases()[[3]]
  k <- length(case$g)
  b <- stats::runif(k, pmax(case$lo, -3), pmin(case$hi, 3))
  z <- c(pmax(b, 0), pmax(-b, 0))
  bad <- character()
  for (scale in c(1, 1e-3)) {
    p <- inner_split(case, scale)
    split <- 0.5 * sum(z * (p$H %*% z)) + sum(p$f * z)
    inner <- 0.5 *
      sum(b * (case$H %*% b)) -
      sum(case$g * b) +
      sum(case$la * abs(b)) +
      0.5 * sum(case$ri * b^2)
    if (abs(split - scale * inner) > 1e-12 * max(1, abs(scale * inner))) {
      bad <- c(bad, "objective")
    }
    # z is within the bounds form's box, and the rows form's rows hold.
    if (!all(z >= p$lower & z <= p$upper)) {
      bad <- c(bad, "box")
    }
    q <- inner_split(case, scale, rows = TRUE)
    if (max(abs(as.vector(q$A %*% z) - b)) > 1e-15) bad <- c(bad, "rows")
  }
  if (!identical(inner_beta(z), b)) {
    bad <- c(bad, "inner_beta")
  }
  expect_identical(bad, character())
})

test_that("lp_vertex_optimum() finds the published optimum, and NULL when infeasible", {
  wyndor <- qp_problem(
    NULL,
    -c(3, 5),
    A = rbind(c(1, 0), c(0, 2), c(3, 2)),
    bl = -Inf,
    bu = c(4, 12, 18),
    lower = 0
  )
  v <- lp_vertex_optimum(wyndor)
  none <- qp_problem(
    NULL,
    c(1, 1),
    A = matrix(c(1, 1), 1),
    bl = 3,
    bu = Inf,
    lower = 0,
    upper = 1
  )
  expect_identical(
    list(
      x = rel_err(v$x, c(2, 6)) < 1e-12,
      value = rel_err(v$value, -36) < 1e-12,
      none = lp_vertex_optimum(none)
    ),
    list(x = TRUE, value = TRUE, none = NULL)
  )
})

test_that("psd_known_qp() is a KKT point by construction, with a singular H", {
  withr::local_seed(31)
  p <- psd_known_qp(n = 6, rank = 3, r = 3, n_active = 3)
  k <- kkt_residuals(p, p$x0, p$duals0)
  expect_identical(
    list(
      kkt = max(unlist(k)) < 1e-14,
      rank = qr(p$H)$rank,
      active = sum(p$duals0 != 0),
      value = p$value == 0.5 * sum(p$x0 * (p$H %*% p$x0)) + sum(p$f * p$x0)
    ),
    list(kkt = TRUE, rank = 3L, active = 3L, value = TRUE)
  )
})

test_that("enumerate_binaries() finds a hand-worked optimum, its ties, and NULL", {
  skip_if_not_installed("quadprog")
  # min 1/2 |x|^2 - 0.3 x1 - 0.8 x2 over {0, 1}^2: (0, 1), -0.3. With
  # f = -(0.5, 0.5) the four corners tie at 0. The {0, 1} default where
  # neither bound is given; a binary row, x1 + x2 in {1, 4} with f = -(1,
  # 1): (0.5, 0.5), -0.75, where the row as an interval would give (1, 1),
  # -1. And no assignment feasible: x1 in {0, 1} with x1 >= 2 by a row.
  p <- qp_problem(diag(2), c(-0.3, -0.8), lower = 0, upper = 1)
  ora <- enumerate_binaries(p, 1:2, leaf = quadprog_leaf)
  tie <- p
  tie$f <- c(-0.5, -0.5)
  q <- qp_problem(diag(2), c(-0.3, -0.8))
  r <- qp_problem(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = 1, bu = 4)
  s <- qp_problem(
    diag(1),
    0,
    A = matrix(1),
    bl = 2,
    bu = Inf,
    lower = 0,
    upper = 1
  )
  got <- list(
    x = round(ora$x, 12),
    value = round(ora$value, 12),
    ties = ora$ties,
    tie = enumerate_binaries(tie, 1:2, leaf = quadprog_leaf)$ties,
    default = round(enumerate_binaries(q, 1:2, leaf = quadprog_leaf)$value, 12),
    row = round(
      enumerate_binaries(r, binary_rows = 1, leaf = quadprog_leaf)$value,
      12
    ),
    none = enumerate_binaries(s, 1, leaf = quadprog_leaf)
  )
  expect_identical(
    got,
    list(
      x = c(0, 1),
      value = -0.3,
      ties = 1L,
      tie = 4L,
      default = -0.3,
      row = -0.75,
      none = NULL
    )
  )
})

test_that("the leaves are NULL when infeasible, and kkt_leaf() takes nothing on trust", {
  skip_if_not_installed("quadprog")
  infeasible <- qp_problem(
    diag(2),
    c(0, 0),
    lower = c(1, 0),
    upper = c(1, 1),
    A = matrix(1, 1, 2),
    bl = 3,
    bu = 3
  )
  # An outcome that is neither a solution nor infeasible is an error.
  unbounded <- qp_problem(NULL, c(-1, 0), lower = 0)
  err <- stop_of(kkt_leaf(unbounded))
  # quadprog's other errors are the oracle failing, not an infeasible leaf
  # (zuqp#70): a singular H is rethrown.
  singular <- stop_of(quadprog_leaf(
    qp_problem(diag(c(1, 0)), c(0, 0), lower = 0, upper = 1)
  ))
  expect_identical(
    list(
      quadprog = quadprog_leaf(infeasible),
      kkt = kkt_leaf(infeasible),
      lp = lp_leaf(utils::modifyList(infeasible, list(H = NULL))),
      unbounded = grepl("unbounded", conditionMessage(err), fixed = TRUE),
      singular = !is.null(singular) &&
        grepl("positive definite", conditionMessage(singular))
    ),
    list(
      quadprog = NULL,
      kkt = NULL,
      lp = NULL,
      unbounded = TRUE,
      singular = TRUE
    )
  )
})

test_that("random_miqp() is feasible at x0, its binaries on their sides", {
  withr::local_seed(37)
  bad <- character()
  for (rank in c(5, 2)) {
    p <- random_miqp(n = 5, nb = 3, r = 2, rank = rank)
    b <- p$binary
    at <- as.vector(p$A %*% p$x0)
    ok <- c(
      sides = all(p$x0[b] == p$lower[b] | p$x0[b] == p$upper[b]),
      box = all(p$x0 >= p$lower & p$x0 <= p$upper),
      rows = all(at >= p$bl & at <= p$bu),
      rank = identical(qr(p$H)$rank, as.integer(rank))
    )
    if (!all(ok)) bad <- c(bad, paste(rank, names(ok)[!ok]))
  }
  p <- random_miqp(n = 4, nb = 2, r = 1, zero_one = TRUE)
  if (!identical(c(p$lower[1:2], p$upper[1:2]), c(0, 0, 1, 1))) {
    bad <- c(bad, "zero_one")
  }
  expect_identical(bad, character())
})

test_that("the helpers pass binary as given, not binary_rows in its place", {
  # problem$binary would match binary_rows partially when there is no
  # binary: the helpers read problem[["binary"]].
  p <- qp_problem(
    diag(2),
    c(1, 1),
    A = matrix(1, 1, 2),
    bl = 0,
    bu = 1,
    lower = 0,
    upper = 1
  )
  p$binary_rows <- 1L
  expect_identical(
    list(
      daqp_view(p)$sense,
      solve_binary(p)$status,
      solve_raw(p)$status,
      qp_solve_model(model_binary(p))$status
    ),
    list(c(0L, 0L, 16L), "optimal", "optimal", "optimal")
  )
})

test_that("binary_diff() is empty for the enumerated optimum and names each difference", {
  skip_if_not_installed("quadprog")
  p <- qp_problem(diag(2), c(-0.3, -0.8), lower = 0, upper = 1)
  ora <- enumerate_binaries(p, 1:2, leaf = quadprog_leaf)
  good <- list(x = c(0, 1), value = -0.3, success = TRUE, status = "optimal")
  diff_of <- function(...) {
    binary_diff(utils::modifyList(good, list(...)), ora, p$lower, p$upper, 1:2)
  }
  expect_identical(
    list(
      good = diff_of(),
      status = diff_of(success = FALSE, status = "infeasible"),
      value = grepl("^value", diff_of(value = -0.2)),
      x = any(grepl("^x off", diff_of(x = c(1, 0)))),
      sides = diff_of(x = c(0, 1 - 1e-9))
    ),
    list(
      good = character(),
      status = "status infeasible",
      value = TRUE,
      x = TRUE,
      sides = "a binary off its sides"
    )
  )
})

test_that("inner_diff() is empty for the oracle's own answer and names each difference", {
  case <- inner_cases()[[4]]
  ora <- inner_oracle(case$H, case$g, case$la, case$ri, case$lo, case$hi)
  # A zero at the lower bound 0 moved off it: both patterns change.
  zero <- which(ora$beta == 0 & case$lo == 0)[[1]]
  b <- ora$beta
  b[zero] <- 1e-12
  expect_identical(
    list(
      own = inner_diff(ora$beta, case, ora),
      moved = inner_diff(b, case, ora),
      off = any(grepl("^b off", inner_diff(ora$beta + 1e-6, case, ora)))
    ),
    list(
      own = character(),
      moved = c("zero pattern", "lower-bound pattern"),
      off = TRUE
    )
  )
})

test_that("outcome_class() and kkt_diff() report what they are given", {
  p <- qp_problem(
    diag(2),
    c(-2, -2),
    A = matrix(1, 1, 2),
    bu = 1,
    lower = c(0.75, -Inf)
  )
  good <- list(x = c(0.75, 0.25), duals = c(-0.5, 0, 1.75), success = TRUE)
  expect_identical(
    list(
      taken = outcome_class(1),
      refused = outcome_class(qp_settings(iter_limit = 0)),
      kkt = kkt_diff(p, good),
      wrong = any(grepl(
        "^stationarity",
        kkt_diff(p, utils::modifyList(good, list(duals = c(0.5, 0, 1.75))))
      )),
      failed = kkt_diff(p, list(success = FALSE, status = "infeasible"))
    ),
    list(
      taken = "taken",
      refused = "zuqp_invalid_argument",
      kkt = character(),
      wrong = TRUE,
      failed = "status infeasible"
    )
  )
})

test_that("under_gctorture() reads gctorture's step and leaves it", {
  # The Maros-Meszaros floor depends on it: a helper that always said FALSE
  # would put the whole set under gctorture, one that always said TRUE would
  # take it out of every other run.
  outer <- gctorture2(0)
  withr::defer(gctorture2(outer))
  off <- under_gctorture()
  # A step this wide collects almost never, so the test stays cheap.
  gctorture2(100000000L)
  on <- under_gctorture()
  step <- gctorture2(0)
  expect_identical(list(off, on, step), list(FALSE, TRUE, 100000000L))
})

test_that("mm_diff() sees a wrong objective, a failure and a KKT residual", {
  p <- qp_problem(diag(2), c(-1, -1), lower = c(0, 0))
  p$constant <- 1
  p$opt <- 0
  good <- list(success = TRUE, value = -1, x = c(1, 1), duals = c(0, 0))
  expect_identical(mm_diff(p, good), character())
  off <- good
  off$value <- -1 + 2e-6
  expect_match(mm_diff(p, off), "^objective")
  expect_identical(
    mm_diff(p, list(success = FALSE, status = "infeasible")),
    "status infeasible"
  )
  kkt <- good
  kkt$x <- c(1, 0.5)
  expect_match(mm_diff(p, kkt), "stationarity", all = FALSE)
})

test_that("the small-cost cases are KKT points, and vertex enumeration agrees", {
  # helper-small-costs.R's optima, duals and values are worked out by hand
  # or planted: each is a KKT point of its problem with duals of the right
  # sign, so it is optimal; vertex enumeration, none of zuqp's code, finds
  # the same point where it is cheap. n constraints are tight, each with a
  # nonzero dual, so the optimum is a vertex and unique.
  cases <- list(
    km3 = klee_minty(3),
    km5 = klee_minty(5),
    km7 = klee_minty(7),
    chvatal = chvatal(),
    wyndor = wyndor()
  )
  for (seed in 1001:1005) {
    cases[[sprintf("planted %d", seed)]] <- planted_lp(seed)
  }
  bad <- character()
  for (name in names(cases)) {
    case <- cases[[name]]
    k <- kkt_residuals(case$p, case$x, case$duals)
    n <- length(case$x)
    rows <- c(case$x, as.vector(case$p$A %*% case$x))
    up <- c(
      rep_len(if (is.null(case$p$upper)) Inf else case$p$upper, n),
      case$p$bu
    )
    tight <- sum(abs(rows[seq_len(n)]) < 1e-12) +
      sum(abs(rows[-seq_len(n)] - up[-seq_len(n)]) < 1e-9)
    d <- c(
      if (max(unlist(k)) > 1e-12) "not a KKT point",
      if (abs(sum(case$p$f * case$x) - case$value) > 1e-12 * abs(case$value)) {
        "value"
      },
      if (tight != n) sprintf("%d tight, not %d", tight, n),
      # Strict complementarity: every tight constraint has a nonzero dual.
      if (sum(case$duals != 0) != n) {
        sprintf("%d nonzero duals, not %d", sum(case$duals != 0), n)
      }
    )
    if (!startsWith(name, "planted")) {
      v <- lp_vertex_optimum(case$p)
      if (rel_err(v$x, case$x) > 1e-12) d <- c(d, "vertices")
    }
    if (length(d)) bad <- c(bad, sprintf("%s: %s", name, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("small_cost_diff() is empty for the optimum and names each difference", {
  case <- chvatal()
  s <- 1e-8
  good <- list(
    status = "optimal",
    success = TRUE,
    x = case$x,
    duals = s * case$duals,
    value = s * case$value
  )
  expect_identical(small_cost_diff(case, good, s), character())
  off_x <- good
  off_x$x <- case$x + c(1e-6, 0, 0)
  off_duals <- good
  off_duals$duals <- s * (case$duals + c(0, 0, 0, 1e-6, 0, 0))
  wrong_sign <- good
  wrong_sign$duals <- s * c(0, 3, 0, 1, 0, 1)
  off_value <- good
  off_value$value <- s * (case$value + 1e-6)
  failed <- list(status = "optimal_inexact", success = FALSE)
  expect_match(small_cost_diff(case, off_x, s), "^x off", all = FALSE)
  expect_match(small_cost_diff(case, off_duals, s), "^duals off", all = FALSE)
  expect_match(
    small_cost_diff(case, wrong_sign, s),
    "complementarity Inf",
    all = FALSE
  )
  expect_match(small_cost_diff(case, off_value, s), "^value", all = FALSE)
  expect_identical(small_cost_diff(case, failed, s), "status optimal_inexact")
})

test_that("the S1 cases are certified, and active_set_certificate() sees each break", {
  # zuqp#42's fixture (s1_small_cost_cases()): each optimum is a KKT point
  # of its active set, so optimal. A multiplier moved breaks stationarity;
  # a lower side read as the upper misses the side, and its multiplier has
  # the lower side's sign; a value 1% off is not the objective at x.
  cases <- s1_small_cost_cases()
  ok <- lapply(cases, active_set_certificate)
  case <- cases$j239
  broken <- function(edit) {
    c2 <- case
    c2$optimum <- edit(c2$optimum)
    active_set_certificate(c2)
  }
  first <- which(case$optimum$active == 1)[1]
  expect_identical(
    list(
      ok = ok,
      stationarity = startsWith(
        broken(function(o) {
          o$mu[1] <- o$mu[1] * 1.001
          o
        }),
        "stationarity"
      )[1],
      side = broken(function(o) {
        o$active[first] <- 2L
        o
      }),
      value = broken(function(o) {
        o$value <- o$value * 1.01
        o
      })
    ),
    list(
      ok = list(j17 = character(), j44 = character(), j239 = character()),
      stationarity = TRUE,
      side = c("an active side missed", "a multiplier of the wrong sign"),
      value = "value is not the objective at x"
    )
  )
})

test_that("kkt_certified() certifies the KKT point a guess names, and only it", {
  # min 1/2 x'x + (-2, 0.5)'x over [-1, 1]^2, by hand: the optimum is
  # (1, -0.5), x1 at its upper side with multiplier 1 (-(x1 - 2)), value
  # -1.625. A guess 1e-6 off names the same set; one at x1's lower side
  # names a multiplier of the wrong sign (3), and is no certificate, unless
  # x1 is fixed there, an equality, whose multiplier has either sign. An
  # infeasible leaf is NULL to certified_leaf(), and a leaf no guess
  # certifies is an error.
  p <- qp_problem(diag(2), c(-2, 0.5), lower = -1, upper = 1)
  fixed <- updated(p, list(lower = c(-1, -1), upper = c(-1, 1)))
  empty <- updated(p, list(A = matrix(1, 1, 2), bl = 5, bu = Inf))
  near <- function(o, x, mu, value) {
    max(abs(o$x - x)) <= 1e-14 &&
      max(abs(o$mu - mu)) <= 1e-14 &&
      abs(o$value - value) <= 1e-14
  }
  leaf <- certified_leaf(p)
  expect_identical(
    list(
      exact = near(kkt_certified(p, c(1, -0.5)), c(1, -0.5), 1, -1.625),
      active = kkt_certified(p, c(1, -0.5))$active,
      near = near(kkt_certified(p, c(1 - 1e-6, -0.5)), c(1, -0.5), 1, -1.625),
      wrong_side = kkt_certified(p, c(-1, -0.5)),
      equality = near(kkt_certified(fixed, c(-1, -0.5)), c(-1, -0.5), 3, 2.375),
      leaf = max(abs(leaf$x - c(1, -0.5))) <= 1e-14 &&
        abs(leaf$value + 1.625) <= 1e-14,
      empty = certified_leaf(empty)
    ),
    list(
      exact = TRUE,
      active = c(2L, 0L),
      near = TRUE,
      wrong_side = NULL,
      equality = TRUE,
      leaf = TRUE,
      empty = NULL
    )
  )
  origin <- function(problem, settings) list(status = "optimal", x = c(0, 0))
  expect_error(certified_leaf(p, solve = origin), class = "simpleError")
})

test_that("certified_diff() is empty for the optimum and names each difference", {
  case <- s1_small_cost_cases()$j17
  o <- case$optimum
  good <- list(status = "optimal", success = TRUE, x = o$x, value = o$value)
  off_x <- good
  off_x$x <- o$x + c(1e-7, rep(0, length(o$x) - 1))
  off_value <- good
  off_value$value <- o$value * (1 + 2e-6)
  failed <- list(status = "optimal_inexact", success = FALSE)
  expect_identical(
    list(
      good = certified_diff(good, case),
      x = startsWith(certified_diff(off_x, case), "x off by"),
      value = startsWith(certified_diff(off_value, case), "value"),
      failed = certified_diff(failed, case)
    ),
    list(
      good = character(),
      x = TRUE,
      value = TRUE,
      failed = "status optimal_inexact, success FALSE"
    )
  )
})

test_that("km_leaf() is each leaf's optimum, by its KKT conditions worked out by hand", {
  # The leaf x = (x1, 0, b3 - 8 x1) with x1 fixed: row 3's dual s pays for
  # x3's cost -s; x2's bound takes 4 s - 2 s, at its lower side; x1's fixed
  # bound the rest, -4 s - H11 x1. Stationarity to rounding, the signs at
  # their sides, every constraint met: optimal for the convex leaf, at any
  # scale, with no solver involved. The LP's leaves agree with
  # lp_vertex_optimum() as well.
  Hs <- list(diag(c(0, 1, 0)), diag(c(1, 0, 0)), NULL)
  bad <- character()
  for (h in seq_along(Hs)) {
    for (s in c(1, 1e-6)) {
      for (b3 in c(125, 1e7)) {
        for (x1 in 0:1) {
          leaf <- km_binary(Hs[[h]], s = s, b3 = b3, box = TRUE)
          leaf$lower <- c(x1, 0, 0)
          leaf$upper[1] <- x1
          sol <- km_leaf(leaf)
          h11 <- if (is.null(leaf$H)) 0 else leaf$H[1, 1]
          duals <- c(-4 * s - h11 * x1, -2 * s, 0, 0, 0, s)
          hx <- if (is.null(leaf$H)) 0 else as.vector(leaf$H %*% sol$x)
          g <- hx +
            leaf$f +
            duals[1:3] +
            as.vector(crossprod(leaf$A, duals[4:6]))
          rows <- as.vector(leaf$A %*% sol$x)
          what <- sprintf("H %d, s %g, b3 %g, x1 %d", h, s, b3, x1)
          terms <- c(hx, leaf$f, duals, crossprod(leaf$A, duals[4:6]))
          if (max(abs(g)) > 1e-14 * max(abs(terms))) {
            bad <- c(bad, paste(what, "stationarity"))
          }
          if (
            any(sol$x < leaf$lower) ||
              any(sol$x > leaf$upper) ||
              any(rows > leaf$bu)
          ) {
            bad <- c(bad, paste(what, "infeasible"))
          }
          if (rows[3] != leaf$bu[3] || sol$x[2] != 0) {
            bad <- c(bad, paste(what, "a dual's side is not active"))
          }
          v <- sum(leaf$f * sol$x) + h11 * x1^2 / 2
          if (!identical(sol$value, v)) {
            bad <- c(bad, paste(what, "value"))
          }
          if (is.null(leaf$H) && s == 1) {
            ora <- lp_vertex_optimum(leaf)
            if (max(abs(ora$x - sol$x)) > 1e-9 * b3) {
              bad <- c(bad, paste(what, "not lp_vertex_optimum()'s"))
            }
          }
        }
      }
    }
  }
  expect_identical(bad, character())
})

test_that("indicator_miqp() zeroes its binaries' curvature and scales only f", {
  one <- withr::with_seed(3, indicator_miqp(n = 6, nb = 2, r = 2))
  small <- withr::with_seed(3, indicator_miqp(n = 6, nb = 2, r = 2, s = 1e-4))
  expect_identical(
    list(
      rows = one$H[1:2, ],
      cols = one$H[, 1:2],
      block_pd = min(eigen(one$H[3:6, 3:6], only.values = TRUE)$values) > 0,
      f = small$f,
      H = small$H,
      sides = small[c("lower", "upper", "bl", "bu")],
      binary = one$binary
    ),
    list(
      rows = matrix(0, 2, 6),
      cols = matrix(0, 6, 2),
      block_pd = TRUE,
      f = one$f * 1e-4,
      H = one$H,
      sides = one[c("lower", "upper", "bl", "bu")],
      binary = 1:2
    )
  )
})

test_that("indicator_leaf() is the leaf's optimum, valued with the caller's H", {
  # min 1/2 (2 x2^2) + x1 - 2 x2 with x1 fixed at 1 and x2 in [-5, 5]:
  # x2 = 1, value 1 + 1 - 2 = 0. H has no curvature for x1, which quadprog
  # cannot take: the fixed variable's +1 is not in the value. A leaf with no
  # feasible point is NULL.
  leaf <- qp_problem(diag(c(0, 2)), c(1, -2), lower = c(1, -5), upper = c(1, 5))
  sol <- indicator_leaf(leaf)
  none <- qp_problem(
    diag(c(0, 2)),
    c(1, -2),
    A = matrix(c(1, 0), 1),
    bl = 2,
    bu = Inf,
    lower = c(1, -5),
    upper = c(1, 5)
  )
  expect_identical(
    list(
      x = round(sol$x, 12),
      value = round(sol$value, 12),
      none = indicator_leaf(none)
    ),
    list(x = c(1, 1), value = 0, none = NULL)
  )
})

test_that("wrong_success() is empty for a right success and names each difference", {
  skip_if_not_installed("quadprog")
  # min 1/2 |x|^2 - 0.3 x1 - 0.8 x2 over x1 in {0, 1}, x2 in [0, 1]: (0,
  # 0.8), -0.32. Off in value by 1e-6 relative, on the other side of the
  # binary, or a bound violated by 1e-6: each named. No success claims
  # nothing; a success with no feasible assignment is named.
  p <- qp_problem(diag(2), c(-0.3, -0.8), lower = 0, upper = 1)
  p$binary <- 1L
  ora <- enumerate_binaries(p, 1L, leaf = quadprog_leaf)
  good <- list(x = c(0, 0.8), value = -0.32, success = TRUE)
  w <- function(...) wrong_success(utils::modifyList(good, list(...)), ora, p)
  got <- list(
    right = w(),
    value = length(w(value = -0.32 * (1 + 1e-6))) > 0,
    binary = length(w(x = c(1, 0.8), value = -0.32)) > 0,
    infeasible = any(grepl("infeasibility", w(x = c(0, 1 + 1e-6)))),
    no_success = w(x = c(0.5, 7), value = 99, success = FALSE),
    none = wrong_success(good, NULL, p)
  )
  expect_identical(
    got,
    list(
      right = character(),
      value = TRUE,
      binary = TRUE,
      infeasible = TRUE,
      no_success = character(),
      none = "a success where no assignment is feasible"
    )
  )
})
