# Scaled KKT residuals of a solution of
#
#   min 1/2 x'Hx + f'x  s.t.  lower <= x <= upper,  bl <= A x <= bu
#
# computed from the problem as the test wrote it, with none of zuqp's code,
# so that they check qp_solve()'s x and duals rather than restate them
# (roadmap Stage 2, "Optimality"). `duals` is in zuqp's order and signs
# (design section 5, D16): bounds then rows, positive at an upper side,
# negative at a lower side.
#
# * stationarity: max |H x + f + duals[1:n] + t(A) duals[-(1:n)]|, over the
#   largest of the terms it sums (and 1);
# * infeasibility: the largest violation of a bound or row, over the largest
#   finite side or row value (and 1);
# * complementarity: the largest |dual| times its distance from the side its
#   sign names, over the product of the two scales. A nonzero dual whose
#   side is infinite gives Inf.
kkt_residuals <- function(problem, x, duals) {
  n <- length(x)
  H <- problem$H
  f <- if (is.null(problem$f)) rep(0, n) else as.vector(problem$f)
  A <- problem$A
  if (!is.null(A)) {
    A <- as.matrix(A)
    storage.mode(A) <- "double"
  }
  r <- if (is.null(A)) 0L else nrow(A)
  side <- function(v, len, default) {
    if (is.null(v)) rep(default, len) else rep_len(as.vector(v), len)
  }
  lo <- c(side(problem$lower, n, -Inf), side(problem$bl, r, -Inf))
  up <- c(side(problem$upper, n, Inf), side(problem$bu, r, Inf))

  Hx <- if (is.null(H)) rep(0, n) else as.vector(as.matrix(H) %*% x)
  lam_b <- duals[seq_len(n)]
  lam_r <- duals[n + seq_len(r)]
  At_lam <- if (r > 0) as.vector(crossprod(A, lam_r)) else rep(0, n)
  g <- Hx + f + lam_b + At_lam
  scale_g <- max(1, abs(Hx), abs(f), abs(lam_b), abs(At_lam))

  rows <- c(x, if (r > 0) as.vector(A %*% x))
  scale_b <- max(1, abs(lo[is.finite(lo)]), abs(up[is.finite(up)]), abs(rows))
  violation <- pmax(0, lo - rows, rows - up)

  gap <- rep(0, length(duals))
  pos <- duals > 0
  neg <- duals < 0
  gap[pos] <- abs(up[pos] - rows[pos])
  gap[neg] <- abs(rows[neg] - lo[neg])

  list(
    stationarity = max(abs(g)) / scale_g,
    infeasibility = max(violation) / scale_b,
    complementarity = max(0, abs(duals) * gap) / (scale_g * scale_b)
  )
}

# The residuals of `res` within tolerance: stationarity and
# complementarity to `tol`, infeasibility to `primal_tol` (DAQP leaves a
# constraint violated by less than primal_tol out of the working set).
expect_kkt <- function(problem, res, tol = 1e-8, primal_tol = 1e-6) {
  expect_true(isTRUE(res$success), label = "the solve succeeded")
  k <- kkt_residuals(problem, res$x, res$duals)
  expect_lte(k$stationarity, tol, label = "stationarity")
  expect_lte(k$infeasibility, primal_tol, label = "infeasibility")
  expect_lte(k$complementarity, tol, label = "complementarity")
  invisible(k)
}

# qp_solve() on a problem written as a list, its KKT residuals checked when
# it succeeds: every solution a test makes through here has them checked.
solve_checked <- function(problem, settings = qp_settings(), tol = 1e-8) {
  res <- qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    settings = settings
  )
  if (isTRUE(res$success)) {
    expect_kkt(problem, res, tol = tol, primal_tol = settings$primal_tol)
  }
  res
}

# A problem as a list, for solve_checked() and kkt_residuals().
qp_problem <- function(
  H,
  f = NULL,
  A = NULL,
  bl = NULL,
  bu = NULL,
  lower = NULL,
  upper = NULL
) {
  list(H = H, f = f, A = A, bl = bl, bu = bu, lower = lower, upper = upper)
}

# H x + f + duals[1:n] + t(A) duals[-(1:n)], unscaled: zero at a KKT point
# (design section 5), for problems whose terms are of order 1.
stationarity <- function(problem, res) {
  n <- length(res$x)
  A <- problem$A
  g <- as.vector(problem$H %*% res$x) + problem$f + res$duals[seq_len(n)]
  if (!is.null(A)) {
    g <- g + as.vector(t(A) %*% res$duals[-seq_len(n)])
  }
  g
}

# The KKT residuals of `res` that are out of tolerance, as text, character()
# when none is: expect_kkt()'s test, for loops that collect and assert once.
kkt_diff <- function(problem, res, tol = 1e-8, primal_tol = 1e-6) {
  if (!isTRUE(res$success)) {
    return(sprintf("status %s", res$status))
  }
  k <- kkt_residuals(problem, res$x, res$duals)
  out <- character()
  if (k$stationarity > tol) {
    out <- c(out, sprintf("stationarity %g", k$stationarity))
  }
  if (k$infeasibility > primal_tol) {
    out <- c(out, sprintf("infeasibility %g", k$infeasibility))
  }
  if (k$complementarity > tol) {
    out <- c(out, sprintf("complementarity %g", k$complementarity))
  }
  out
}
