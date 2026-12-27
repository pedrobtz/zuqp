# The oracles of test-quadprog.R: quadprog::solve.QP() itself, and the KKT
# conditions of quadprog's own problem,
#
#   min 1/2 x'Dx - d'x  s.t.  A[, eq]'x = b[eq],  A[, -eq]'x >= b[-eq],
#
# computed from its arguments with none of zuqp's code.

# solve.QP()'s arguments for a random strictly convex problem: the bounds
# and rows of random_convex_qp() as columns of Amat (to_quadprog()), with
# `x0` the feasible point they were built around.
random_quadprog <- function(n, r, n_eq = 0) {
  p <- random_convex_qp(n, r, n_eq = n_eq)
  q <- to_quadprog(p)
  list(
    Dmat = q$Dmat,
    dvec = q$dvec,
    Amat = q$Amat,
    bvec = q$bvec,
    meq = q$meq,
    x0 = p$x0
  )
}

# The same problem with two columns no point meets together, a'x >= c + 1
# and a'x <= c + 1/2 (as -a'x >= -c - 1/2) for a random a and c = a'x0;
# with `equality`, a'x = c and a'x = c + 1 as the first two columns instead.
make_infeasible <- function(qp, equality = FALSE) {
  a <- stats::rnorm(nrow(qp$Amat))
  c0 <- sum(a * qp$x0)
  if (equality) {
    qp$Amat <- cbind(a, a, qp$Amat, deparse.level = 0)
    qp$bvec <- c(c0, c0 + 1, qp$bvec)
    qp$meq <- qp$meq + 2
  } else {
    qp$Amat <- cbind(qp$Amat, a, -a, deparse.level = 0)
    qp$bvec <- c(qp$bvec, c0 + 1, -c0 - 0.5)
  }
  qp
}

# A call of `fun` (qp_solve_quadprog or quadprog::solve.QP) on a problem
# in solve.QP()'s terms.
call_quadprog <- function(fun, qp) {
  fun(qp$Dmat, qp$dvec, qp$Amat, qp$bvec, qp$meq)
}

# Scaled KKT residuals of a result `sol` in solve.QP()'s shape for the
# problem `qp`, from the arguments alone:
#
# * stationarity: D x - d - A lambda, where the inequalities' lambda is
#   sol$Lagrangian and the equalities' is fitted by least squares (base R's
#   QR), since their sign is either (quadprog's is arbitrary, zuqp's abs()),
#   over the largest of the terms (and 1);
# * infeasibility: the largest violation of a column, over the largest of
#   b and A'x (and 1);
# * complementarity: the largest lambda times its column's slack, over the
#   product of the two scales;
# * sign: the most negative inequality multiplier (0 if none is);
# * equality: how far the fitted equality multipliers' sizes are from
#   sol$Lagrangian's sizes, over the largest (and 1).
quadprog_kkt <- function(qp, sol) {
  D <- as.matrix(qp$Dmat)
  A <- as.matrix(qp$Amat)
  storage.mode(D) <- storage.mode(A) <- "double"
  x <- sol$solution
  d <- as.vector(qp$dvec)
  b <- if (is.null(qp$bvec)) rep(0, ncol(A)) else as.vector(qp$bvec)
  q <- ncol(A)
  eq <- seq_len(qp$meq)
  ineq <- setdiff(seq_len(q), eq)
  lam <- sol$Lagrangian

  Dx <- as.vector(D %*% x)
  A_lam <- as.vector(A[, ineq, drop = FALSE] %*% lam[ineq])
  g <- Dx - d - A_lam
  mu <- numeric(0)
  if (length(eq) > 0) {
    Aeq <- A[, eq, drop = FALSE]
    mu <- qr.coef(qr(Aeq), g)
    mu[is.na(mu)] <- 0
    g <- g - as.vector(Aeq %*% mu)
  }
  scale_g <- max(1, abs(Dx), abs(d), abs(A_lam), abs(mu))

  Ax <- as.vector(crossprod(A, x))
  slack <- Ax - b
  scale_b <- max(1, abs(b), abs(Ax))
  violation <- c(0, -slack[ineq], abs(slack[eq]))

  list(
    stationarity = max(abs(g)) / scale_g,
    infeasibility = max(violation) / scale_b,
    complementarity = max(0, lam[ineq] * abs(slack[ineq])) /
      (scale_g * scale_b),
    sign = min(0, lam[ineq]),
    equality = max(0, abs(abs(mu) - abs(lam[eq]))) / max(1, abs(mu))
  )
}

# The residuals of `sol` within tolerance.
expect_quadprog_kkt <- function(qp, sol, tol = 1e-8, primal_tol = 1e-6,
                                label = "") {
  k <- quadprog_kkt(qp, sol)
  expect_lte(k$stationarity, tol, label = paste(label, "stationarity"))
  expect_lte(k$infeasibility, primal_tol, label = paste(label, "infeasibility"))
  expect_lte(k$complementarity, tol, label = paste(label, "complementarity"))
  expect_gte(k$sign, -tol, label = paste(label, "sign"))
  expect_lte(k$equality, tol, label = paste(label, "equality multipliers"))
  invisible(k)
}

# What a result in solve.QP()'s shape is made of: its names, and each
# field's type and length.
quadprog_shape <- function(sol) {
  list(
    class = class(sol),
    names = names(sol),
    types = vapply(sol, typeof, ""),
    lengths = lengths(sol),
    field_names = lapply(sol, names),
    attributes = lapply(sol, function(v) names(attributes(v)))
  )
}

# ?solve.QP's example, as its help page writes it.
quadprog_example <- function() {
  Dmat <- matrix(0, 3, 3)
  diag(Dmat) <- 1
  list(
    Dmat = Dmat,
    dvec = c(0, 5, 0),
    Amat = matrix(c(-4, -3, 0, 2, 1, 0, 0, -2, 1), 3, 3),
    bvec = c(-8, 2, 0),
    meq = 0
  )
}

# Whether evaluating `expr` stops, and with what condition: NULL if it
# returns.
stop_of <- function(expr) {
  tryCatch(
    {
      expr
      NULL
    },
    error = identity
  )
}
