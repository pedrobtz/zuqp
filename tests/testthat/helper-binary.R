# Binary constraints (D17): the brute-force oracle, by enumeration of the
# binaries, and random problems for it, for test-binary.R and test-limits.R.

# The optimum of a problem with binary bounds `binary` and binary rows
# `binary_rows` (indices), by enumeration: every assignment of each binary to
# one of its two sides, fixed as an equality, and the continuous problem that
# is left solved by `leaf(problem)`, which returns list(x, value) or NULL when
# it is infeasible. The best is list(x, value, ties), `ties` the assignments
# within `tol` of it (relative), or NULL when none is feasible.
enumerate_binaries <- function(
  problem,
  binary = integer(),
  binary_rows = integer(),
  leaf,
  tol = 1e-9
) {
  n <- length(problem$f)
  r <- if (is.null(problem$A)) 0L else nrow(problem$A)
  lower <- rep_len(if (is.null(problem$lower)) -Inf else problem$lower, n)
  upper <- rep_len(if (is.null(problem$upper)) Inf else problem$upper, n)
  bl <- rep_len(if (is.null(problem$bl)) -Inf else problem$bl, r)
  bu <- rep_len(if (is.null(problem$bu)) Inf else problem$bu, r)
  # A binary with neither bound takes 0 or 1 (D17).
  free <- binary[is.infinite(lower[binary]) & is.infinite(upper[binary])]
  lower[free] <- 0
  upper[free] <- 1
  k <- length(binary) + length(binary_rows)
  values <- numeric()
  best <- NULL
  for (code in seq_len(2^k) - 1) {
    pick <- bitwAnd(code, bitwShiftL(1L, seq_len(k) - 1L)) != 0
    leaf_problem <- problem
    lo <- lower
    up <- upper
    nb <- length(binary)
    lo[binary] <- up[binary] <- ifelse(
      pick[seq_len(nb)],
      upper[binary],
      lower[binary]
    )
    leaf_problem$lower <- lo
    leaf_problem$upper <- up
    if (length(binary_rows)) {
      l <- bl
      u <- bu
      l[binary_rows] <- u[binary_rows] <- ifelse(
        pick[nb + seq_along(binary_rows)],
        bu[binary_rows],
        bl[binary_rows]
      )
      leaf_problem$bl <- l
      leaf_problem$bu <- u
    }
    sol <- leaf(leaf_problem)
    if (is.null(sol)) {
      next
    }
    values <- c(values, sol$value)
    if (is.null(best) || sol$value < best$value) {
      best <- sol
    }
  }
  if (is.null(best)) {
    return(NULL)
  }
  best$ties <- sum(abs(values - best$value) <= tol * max(1, abs(best$value)))
  best
}

# A leaf with a positive definite H: quadprog::solve.QP(), on the problem in
# its terms (to_quadprog()); NULL when it calls the constraints inconsistent.
quadprog_leaf <- function(problem) {
  qp <- to_quadprog(problem)
  sol <- tryCatch(
    quadprog::solve.QP(qp$Dmat, qp$dvec, qp$Amat, qp$bvec, qp$meq),
    error = function(e) NULL
  )
  if (is.null(sol)) {
    return(NULL)
  }
  x <- sol$solution
  list(x = x, value = 0.5 * sum(x * (problem$H %*% x)) + sum(problem$f * x))
}

# A leaf with a singular H: qp_solve(), its answer kept only when its scaled
# KKT residuals, computed with none of zuqp's code (kkt_residuals()), show it
# optimal, which for a convex problem they do; "infeasible" is NULL. Any
# other outcome is an error, so the oracle never takes a leaf on trust.
kkt_leaf <- function(problem, tol = 1e-7) {
  res <- qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper
  )
  if (identical(res$status, "infeasible")) {
    return(NULL)
  }
  if (!isTRUE(res$success)) {
    stop("kkt_leaf: the leaf ended ", res$status)
  }
  k <- kkt_residuals(problem, res$x, res$duals)
  if (
    k$stationarity > tol || k$complementarity > tol || k$infeasibility > tol
  ) {
    stop("kkt_leaf: the leaf's KKT residuals are too large")
  }
  list(x = res$x, value = res$value)
}

# A leaf of an LP (H = NULL): its vertices enumerated (lp_vertex_optimum()).
lp_leaf <- function(problem) {
  lp_vertex_optimum(problem)
}

# A random mixed-integer QP: `n` variables, the first `nb` of them binary
# with sides {lower, upper} drawn apart (or {0, 1} when `zero_one`), the rest
# continuous in a box; `r` two-sided rows about a point that one assignment of
# the binaries meets (kept as `x0`), so it is feasible; H positive definite,
# or of rank `rank` when that is below n. Randomness is R's: call it under
# withr::local_seed().
random_miqp <- function(n, nb, r, rank = n, zero_one = FALSE) {
  M <- matrix(stats::rnorm(rank * n), rank)
  H <- crossprod(M) + if (rank >= n) diag(0.5, n) else 0
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  lower <- stats::runif(n, -2, -0.5)
  upper <- stats::runif(n, 0.5, 2)
  if (zero_one) {
    lower[seq_len(nb)] <- 0
    upper[seq_len(nb)] <- 1
  }
  x0 <- stats::runif(n, lower, upper)
  x0[seq_len(nb)] <- ifelse(stats::runif(nb) < 0.5, lower, upper)[seq_len(nb)]
  A <- matrix(stats::rnorm(r * n), r)
  at <- as.vector(A %*% x0)
  p <- qp_problem(
    H,
    5 * stats::rnorm(n),
    A = A,
    bl = at - stats::runif(r, 0.2, 2),
    bu = at + stats::runif(r, 0.2, 2),
    lower = lower,
    upper = upper
  )
  p$binary <- seq_len(nb)
  p$x0 <- x0
  p
}

# qp_solve() of a problem list with its binaries (`binary`, `binary_rows`).
solve_binary <- function(problem, settings = qp_settings()) {
  qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    binary = problem[["binary"]],
    binary_rows = problem[["binary_rows"]],
    settings = settings
  )
}

# qp_model() of the same.
model_binary <- function(problem, settings = qp_settings()) {
  qp_model(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    binary = problem[["binary"]],
    binary_rows = problem[["binary_rows"]],
    settings = settings
  )
}

# How a solve with binaries differs from the enumerated optimum `ora`, as
# text, character() when it agrees: a success, the value to `tol` relative,
# x to `x_tol` when the optimum is the only one, and every binary exactly on
# one of its sides (`lower`, `upper`, after the {0, 1} default).
binary_diff <- function(
  res,
  ora,
  lower,
  upper,
  binary,
  tol = 1e-8,
  x_tol = 1e-6
) {
  out <- character()
  if (!isTRUE(res$success)) {
    return(sprintf("status %s", res$status))
  }
  if (rel_err(res$value, ora$value) > tol) {
    out <- c(
      out,
      sprintf("value %.12g, enumerated %.12g", res$value, ora$value)
    )
  }
  if (ora$ties == 1 && rel_err(res$x, ora$x) > x_tol) {
    out <- c(out, sprintf("x off by %g", rel_err(res$x, ora$x)))
  }
  lower <- rep_len(lower, length(res$x))
  upper <- rep_len(upper, length(res$x))
  xb <- unname(res$x[binary])
  if (!all(xb == lower[binary] | xb == upper[binary])) {
    out <- c(out, "a binary off its sides")
  }
  out
}

# zuqp#35 and #37: branch and bound on DAQP's proximal path, whose incumbent
# is the optimum of a regularised problem. The oracles are enumeration with
# leaves worked out by hand or solved by quadprog, never kkt_leaf(), whose
# check is absolute at small scales.

# Klee and Minty's cube for n = 3 (klee_minty() in helper-small-costs.R)
# with x1 binary in {0, 1}: its costs times `s`, the last row's side `b3`,
# and `H` one of diag(0, 1, 0) (zuqp#35's), diag(1, 0, 0) or NULL. With
# `box`, x3 is bounded by b3 too (zuqp#37). b3 is at least 8.
km_binary <- function(H, s = 1, b3 = 125, box = FALSE) {
  km <- klee_minty(3)$p
  p <- qp_problem(
    H,
    km$f * s,
    A = km$A,
    bl = km$bl,
    bu = c(5, 25, b3),
    lower = 0,
    upper = c(1, Inf, if (box) b3 else Inf)
  )
  p$binary <- 1L
  p
}

# km_binary()'s leaves, worked out by hand. With x1 fixed, the cost of x3 is
# the larger, so the last row is tight, x3 = b3 - 8 x1 - 4 x2, and the
# objective is -s (b3 - 4 x1 - 2 x2), plus x2^2 / 2 or x1^2 / 2 from H: it
# increases with x2 for any s > 0, so x2 = 0. The leaf of x1 = 0 is
# (0, 0, b3), value -s b3; that of x1 = 1 is (1, 0, b3 - 8), value
# -s (b3 - 4), plus 1/2 with H = diag(1, 0, 0). Each is the only optimum of
# its leaf, and x1 = 0 is the problem's, by 4 s (less 1/2 with diag(1, 0,
# 0)). `problem` is the leaf, as enumerate_binaries() passes it.
km_leaf <- function(problem) {
  x1 <- problem$lower[1]
  x <- c(x1, 0, problem$bu[3] - 8 * x1)
  h11 <- if (is.null(problem$H)) 0 else problem$H[1, 1]
  list(x = x, value = sum(problem$f * x) + h11 * x1^2 / 2)
}

# A random MIQP whose binaries are indicators with no curvature: the rows
# and columns of H of random_miqp(zero_one = TRUE)'s binaries zeroed, so that
# H's null space is theirs, and the costs times `s`. The continuous block of
# H stays positive definite.
indicator_miqp <- function(n, nb, r, s = 1) {
  p <- random_miqp(n = n, nb = nb, r = r, zero_one = TRUE)
  p$H[seq_len(nb), ] <- 0
  p$H[, seq_len(nb)] <- 0
  p$f <- p$f * s
  p
}

# A leaf of indicator_miqp(): quadprog on H plus 1 on the diagonal of each
# fixed variable, which with the variable fixed adds only a constant, and
# the value of the problem as given.
indicator_leaf <- function(problem) {
  q <- problem
  fixed <- q$lower == q$upper
  diag(q$H)[fixed] <- diag(q$H)[fixed] + 1
  sol <- quadprog_leaf(q)
  if (is.null(sol)) {
    return(NULL)
  }
  x <- sol$x
  list(x = x, value = 0.5 * sum(x * (problem$H %*% x)) + sum(problem$f * x))
}

# How a success of a solve with binaries is wrong, as text: character() for
# a result without success, which claims nothing, and for a right one. Right
# is binary_diff()'s test with the value relative to the optimum's own size
# (`tol`), not to 1, so that small costs are compared in their own units,
# and every bound and row met to `primal_tol` relative to the problem's
# sides (kkt_residuals()).
wrong_success <- function(
  res,
  ora,
  problem,
  tol = 1e-8,
  x_tol = 1e-6,
  primal_tol = 1e-7
) {
  if (!isTRUE(res$success)) {
    return(character())
  }
  if (is.null(ora)) {
    return("a success where no assignment is feasible")
  }
  n <- length(res$x)
  lower <- rep_len(if (is.null(problem$lower)) -Inf else problem$lower, n)
  upper <- rep_len(if (is.null(problem$upper)) Inf else problem$upper, n)
  binary <- problem[["binary"]]
  free <- binary[is.infinite(lower[binary]) & is.infinite(upper[binary])]
  lower[free] <- 0
  upper[free] <- 1
  out <- binary_diff(res, ora, lower, upper, binary, tol = Inf, x_tol = x_tol)
  if (!isTRUE(abs(res$value - ora$value) <= tol * abs(ora$value))) {
    out <- c(
      out,
      sprintf("value %.12g, enumerated %.12g", res$value, ora$value)
    )
  }
  r <- if (is.null(problem$A)) 0L else nrow(problem$A)
  k <- kkt_residuals(problem, res$x, rep(0, n + r))
  if (!isTRUE(k$infeasibility <= primal_tol)) {
    out <- c(out, sprintf("infeasibility %g", k$infeasibility))
  }
  out
}
