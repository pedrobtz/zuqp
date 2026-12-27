# LPs with known optima, for test-small-costs.R (D23, zuqp#31): DAQP stops
# its proximal iterations on an absolute test, so these come back "optimal"
# at the wrong point once their costs are small. Each case is list(p, x,
# duals, value): the problem (qp_problem()), its unique optimum, the duals in
# zuqp's order and signs (bounds then rows, D16), and the optimal value, all
# worked out from the KKT conditions with none of zuqp's code.

# Klee and Minty's cube in n dimensions, as the minimum of -c'x: c_j =
# 2^(n - j), rows 2 sum_{j < i} 2^(i - j) x_j + x_i <= 5^i, x >= 0. The
# optimum is x = (0, ..., 0, 5^n), with only the last row active (dual 1) and
# the bounds of x_1 to x_{n-1} (duals -2^(n - j), from c_j = 2 * 2^(n - j) -
# dual).
klee_minty <- function(n) {
  A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(i - 1)) {
      A[i, j] <- 2^(i - j + 1)
    }
    A[i, i] <- 1
  }
  list(
    p = qp_problem(
      NULL,
      -2^(n - seq_len(n)),
      A = A,
      bl = -Inf,
      bu = 5^seq_len(n),
      lower = 0
    ),
    x = c(rep(0, n - 1), 5^n),
    duals = c(-2^(n - seq_len(n - 1)), 0, rep(0, n - 1), 1),
    value = -5^n
  )
}

# Chvatal's first example (Linear Programming, ch. 2): max 5 x1 + 4 x2 + 3 x3
# s.t. 2 x1 + 3 x2 + x3 <= 5, 4 x1 + x2 + 2 x3 <= 11, 3 x1 + 4 x2 + 2 x3 <= 8,
# x >= 0. x = (2, 0, 1), 13; rows 1 and 3 active with duals 1 and 1, and the
# bound of x2 with -3 (4 = 3 + 4 - 3).
chvatal <- function() {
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
    duals = c(0, -3, 0, 1, 0, 1),
    value = -13
  )
}

# Hillier and Lieberman's Wyndor Glass: max 3 x1 + 5 x2 s.t. x1 <= 4,
# 2 x2 <= 12, 3 x1 + 2 x2 <= 18, x >= 0. x = (2, 6), 36; rows 2 and 3 active
# with duals 1.5 and 1.
wyndor <- function() {
  list(
    p = qp_problem(
      NULL,
      -c(3, 5),
      A = rbind(c(1, 0), c(0, 2), c(3, 2)),
      bl = -Inf,
      bu = c(4, 12, 18),
      lower = 0
    ),
    x = c(2, 6),
    duals = c(0, 0, 0, 1.5, 1),
    value = -36
  )
}

# A random LP with a planted optimum, the expert's sweep of zuqp#31 in R:
# n = 4 to 20 variables in [0, 100], mr >= n rows A x <= bu with A uniform
# in [-1, 1]; x* has k positive entries, and the first k rows are active at
# x* with duals in [0.1, 1.1], the bounds of the other n - k variables with
# duals in [-1.1, -0.1]; f is what makes them a KKT point. n active
# constraints, independent with probability 1, and strict complementarity
# make the optimum unique. Drawn under its own seed, as the sweep was.
planted_lp <- function(seed) {
  withr::local_seed(seed)
  n <- 4 + seed %% 17
  mr <- n + seed %% 7
  k <- 1 + seed %% n
  A <- matrix(2 * stats::runif(mr * n) - 1, mr, n, byrow = TRUE)
  x <- c(1 + 9 * stats::runif(k), rep(0, n - k))
  bu <- as.vector(A %*% x) + c(rep(0, k), 0.5 + 1.5 * stats::runif(mr - k))
  lam_r <- c(0.1 + stats::runif(k), rep(0, mr - k))
  lam_b <- c(rep(0, k), -(0.1 + stats::runif(n - k)))
  f <- -(lam_b + as.vector(crossprod(A, lam_r)))
  list(
    p = qp_problem(NULL, f, A = A, bl = -Inf, bu = bu, lower = 0, upper = 100),
    x = x,
    duals = c(lam_b, lam_r),
    value = sum(f * x)
  )
}

# The case with its costs times s: x stays, the duals and value scale.
scaled_case <- function(case, s) {
  case$p$f <- s * case$p$f
  case$duals <- s * case$duals
  case$value <- s * case$value
  case
}

# How `res`, a solve of scaled_case(case, s), differs from the case's
# optimum, as text, character() when it agrees. Each is compared in the
# case's units, so that a small s does not make the comparison small: an
# optimal status, x to `tol` relative (rel_err()), the duals over s to
# `dual_tol` relative to the largest, the value over s to `tol`; and the KKT
# residuals
# (kkt_residuals()) of x and the duals over s on the unscaled problem, to
# `tol`, whose complementarity is Inf for a dual of the wrong sign.
small_cost_diff <- function(case, res, s, tol = 1e-9, dual_tol = tol) {
  if (!identical(res$status, "optimal") || !isTRUE(res$success)) {
    return(sprintf("status %s", res$status))
  }
  y <- res$duals / s
  k <- kkt_residuals(case$p, res$x, y)
  out <- c(
    if (rel_err(res$x, case$x) > tol) {
      sprintf("x off by %g", rel_err(res$x, case$x))
    },
    if (max(abs(y - case$duals)) > dual_tol * max(1, abs(case$duals))) {
      sprintf("duals off by %g", max(abs(y - case$duals)))
    },
    if (abs(res$value / s - case$value) > tol * max(1, abs(case$value))) {
      sprintf("value %g, not %g", res$value / s, case$value)
    },
    if (k$stationarity > tol || k$complementarity > tol) {
      sprintf(
        "KKT: stationarity %g, complementarity %g",
        k$stationarity,
        k$complementarity
      )
    },
    if (k$infeasibility > 1e-6) {
      sprintf("KKT: infeasibility %g", k$infeasibility)
    }
  )
  if (is.null(out)) character() else out
}
