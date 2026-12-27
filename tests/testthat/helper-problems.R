# Random strictly convex problems with a known feasible point, for the
# quadprog oracle (test-oracle-quadprog.R), and their translation into
# quadprog::solve.QP()'s arguments. Randomness is R's: call them under
# withr::local_seed().

# n variables, r rows of A; `n_eq` of the rows are equalities through x0, a
# third of the other rows and of the bounds are one-sided, and a few bounds
# are infinite on both sides. Every side is within about 1 of x0 or A x0, so
# some constraints are active at the solution and x0 is always feasible.
random_convex_qp <- function(n, r, n_eq = 0) {
  M <- matrix(stats::rnorm(n * n), n)
  H <- crossprod(M) + diag(n)
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  f <- 3 * stats::rnorm(n)
  x0 <- stats::rnorm(n)
  lower <- x0 - stats::runif(n, 0.05, 1)
  upper <- x0 + stats::runif(n, 0.05, 1)
  side <- sample(c("both", "lower", "upper", "none"), n, TRUE, c(4, 2, 2, 1))
  lower[side %in% c("upper", "none")] <- -Inf
  upper[side %in% c("lower", "none")] <- Inf
  A <- bl <- bu <- NULL
  if (r > 0) {
    A <- matrix(stats::rnorm(r * n), r)
    Ax0 <- as.vector(A %*% x0)
    bl <- Ax0 - stats::runif(r, 0.05, 1)
    bu <- Ax0 + stats::runif(r, 0.05, 1)
    rows <- sample(c("both", "lower", "upper"), r, TRUE, c(2, 1, 1))
    bl[rows == "upper"] <- -Inf
    bu[rows == "lower"] <- Inf
    eq <- seq_len(min(n_eq, r))
    bl[eq] <- bu[eq] <- Ax0[eq]
  }
  problem <- qp_problem(H, f, A, bl, bu, lower, upper)
  problem$x0 <- x0
  problem
}

# solve.QP()'s arguments for a problem in qp_solve()'s terms: Dmat = H,
# dvec = -f, and one column of Amat per finite side, a'x >= b for a lower
# side and -a'x >= -b for an upper one, the equalities first (meq).
# `sign` maps solve.QP()'s Lagrangian back to zuqp's duals: dual_i is the
# sum over i's columns of sign * Lagrangian.
to_quadprog <- function(problem) {
  n <- nrow(problem$H)
  r <- if (is.null(problem$A)) 0 else nrow(problem$A)
  rows <- rbind(diag(n), problem$A)
  lo <- c(rep_len(problem$lower, n), problem$bl)
  up <- c(rep_len(problem$upper, n), problem$bu)
  eq <- which(lo == up)
  low <- setdiff(which(is.finite(lo)), eq)
  upp <- setdiff(which(is.finite(up)), eq)
  list(
    Dmat = problem$H,
    dvec = -problem$f,
    Amat = t(rbind(
      rows[eq, , drop = FALSE],
      rows[low, , drop = FALSE],
      -rows[upp, , drop = FALSE]
    )),
    bvec = c(lo[eq], lo[low], -up[upp]),
    meq = length(eq),
    constraint = c(eq, low, upp),
    sign = c(rep(-1, length(eq)), rep(-1, length(low)), rep(1, length(upp))),
    m = n + r,
    equality = seq_len(n + r) %in% eq
  )
}

# zuqp's duals from solve.QP()'s Lagrangian, through to_quadprog()'s map.
# An equality's comes out of solve.QP() with either sign (D16), so compare
# those up to sign: `qp$equality` marks them.
quadprog_duals <- function(qp, sol) {
  duals <- numeric(qp$m)
  for (k in seq_along(qp$constraint)) {
    i <- qp$constraint[[k]]
    duals[i] <- duals[i] + qp$sign[[k]] * sol$Lagrangian[[k]]
  }
  duals
}

# The largest error of x against ref, relative to the larger of 1 and ref's
# size: the "relative" of the oracle tests' tolerances.
rel_err <- function(x, ref) {
  max(0, abs(x - ref)) / max(1, abs(ref))
}

# The arguments of a valid qp_solve() call: two variables, bounds on both
# sides, and one two-sided row. x = (1, 1) is its solution.
valid_args <- function() {
  list(
    H = diag(2),
    f = c(-1, -1),
    A = matrix(1, 1, 2),
    bl = -1,
    bu = 3,
    lower = c(0, 0),
    upper = c(2, 2)
  )
}

# qp_solve() on valid_args() with the argument `name` set to `value`, NULL
# included, and any other argument changed through `...`.
solve_with <- function(name, value, ...) {
  args <- valid_args()
  args[name] <- list(value)
  more <- list(...)
  args[names(more)] <- more
  do.call(qp_solve, args)
}

# A result without its timings, which differ from run to run, for tests
# that compare two solves.
untimed <- function(res) {
  res[setdiff(names(res), c("solve_time", "setup_time"))]
}

# What evaluating `expr` comes to, as a string, for tests that collect many
# outcomes and assert once (cheaper under gctorture than one expectation
# each): "taken" if it returns, else the first class of its error.
outcome_class <- function(expr) {
  e <- stop_of(expr)
  if (is.null(e)) "taken" else class(e)[[1]]
}
