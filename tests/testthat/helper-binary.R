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
