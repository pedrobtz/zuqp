# Convex QPs with a known solution, multipliers and value: a port of
# generate_test_QP() and generate_test_QP_eq() from DAQP's Julia tests
# (interfaces/daqp-julia/test/utils.jl at v0.12.1, MIT licence, Copyright (c)
# 2022 darnstrom; see inst/COPYRIGHTS), with the multipliers of the known
# solution kept. ctest/generate.c is the same port in C.
#
# The construction, in the Julia's words: transform the QP to an LDP with
# T = L Q' (L diagonal, Q orthogonal), so that u = T x + v, H = T'T and
# f = T'v; choose the active constraints and nonnegative multipliers of
# min ||u||^2 s.t. dlower <= M u <= dupper; make the rest feasible with a
# gap; and map back to x.
#
# `n` variables, `m` constraints of which the first `ms` bound the first ms
# variables (DAQP's layout), `n_active` active at the solution, `n_eq` of
# those then made equalities (general rows first), cond(H) = `kappa`. The
# result is a problem in qp_solve()'s terms (qp_problem()), with:
#
# * x, value: the solution and its objective;
# * duals: its multipliers in zuqp's order and signs (D16): n bounds (0 for
#   the variables past ms, which are free), then the rows;
# * active: the constraints active at it, in the same order.
#
# Randomness is R's: call it under withr::local_seed().
generate_qp <- function(n, m, ms, n_active, n_eq = 0, kappa = 10) {
  stopifnot(
    n >= 2,
    ms >= 0,
    ms <= n,
    m >= ms,
    n_active >= 0,
    n_active <= min(n, m),
    n_eq >= 0,
    n_eq <= n_active,
    kappa >= 1
  )
  # Eigenvalues with cond(H) = kappa; T = diag(sqrt(e)) Q', Tinv = Q diag(1 /
  # sqrt(e)), H = T'T = Q diag(e) Q'.
  e <- c(1, kappa, 1 + (kappa - 1) * stats::runif(n - 2))
  Q <- qr.Q(qr(matrix(stats::rnorm(n * n), n)))
  T <- sqrt(e) * t(Q)
  Tinv <- Q %*% diag(1 / sqrt(e), n)
  H <- crossprod(T)
  # Symmetric to the bit, as a solver may assume.
  H[upper.tri(H)] <- t(H)[upper.tri(H)]

  # M: the simple bounds' rows of Tinv, then random rows.
  M <- rbind(
    Tinv[seq_len(ms), , drop = FALSE],
    matrix(stats::rnorm((m - ms) * n), m - ms, n)
  )

  # The active sets, upper and lower, and multipliers lam >= 0.
  perm <- sample.int(m)
  n_up <- floor(stats::runif(1) * (n_active + 1))
  act <- perm[seq_len(n_active)]
  up_side <- seq_len(n_active) <= n_up
  lam_a <- stats::runif(n_active)
  Ma <- ifelse(up_side, 1, -1) * M[act, , drop = FALSE]
  # u = -Ma' lam and d_a = Ma u: the active rows hold with equality.
  u <- -as.vector(crossprod(Ma, lam_a))
  Mu <- as.vector(M %*% u)
  dup <- dlo <- numeric(m)
  for (k in seq_len(n_active)) {
    row <- act[[k]]
    if (up_side[[k]]) {
      dup[row] <- Mu[row]
      dlo[row] <- dup[row] - (0.01 + stats::runif(1))
    } else {
      dlo[row] <- Mu[row]
      dup[row] <- dlo[row] + (0.01 + stats::runif(1))
    }
  }
  for (row in perm[seq_len(m) > n_active]) {
    dup[row] <- Mu[row] + (0.01 + stats::runif(1))
    dlo[row] <- Mu[row] - (0.01 + stats::runif(1))
  }

  # Back to x: f = T'v, x = Tinv (u - v), A = M[ms:] T, b = d - M v.
  v <- stats::rnorm(n)
  f <- as.vector(crossprod(T, v))
  x <- as.vector(Tinv %*% (u - v))
  A <- M[ms + seq_len(m - ms), , drop = FALSE] %*% T
  Mv <- as.vector(M %*% v)
  bupper <- dup - Mv
  blower <- dlo - Mv

  # The multipliers in DAQP's signs.
  lam <- numeric(m)
  lam[act] <- ifelse(up_side, lam_a, -lam_a)

  # Equalities: n_eq of the active constraints, general rows first,
  # collapsed onto their active side. lam keeps its sign, which an equality
  # allows.
  eq_rows <- c(act[act > ms], act[act <= ms])[seq_len(n_eq)]
  for (row in eq_rows) {
    if (lam[[row]] > 0) {
      blower[[row]] <- bupper[[row]]
    } else {
      bupper[[row]] <- blower[[row]]
    }
  }

  is_active <- seq_len(m) %in% act
  bounds <- seq_len(ms)
  rows <- ms + seq_len(m - ms)
  free <- rep(0, n - ms)
  problem <- qp_problem(
    H = H,
    f = f,
    A = if (m > ms) A,
    bl = if (m > ms) blower[rows],
    bu = if (m > ms) bupper[rows],
    lower = c(blower[bounds], rep(-Inf, n - ms)),
    upper = c(bupper[bounds], rep(Inf, n - ms))
  )
  problem$x <- x
  problem$value <- 0.5 * sum(x * (H %*% x)) + sum(f * x)
  problem$duals <- c(lam[bounds], free, lam[rows])
  problem$active <- c(is_active[bounds], free != 0, is_active[rows])
  problem$kappa <- kappa
  problem
}

# Solves 80 generated problems at cond(H) = `cond` and compares them with
# their known solutions.
expect_generated_solved <- function(cond) {
  withr::local_seed(as.integer(log10(cond)) + 100L)
  for (i in 1:80) {
    n <- sample(2:20, 1)
    ms <- sample(0:n, 1)
    m <- ms + sample(0:20, 1)
    n_active <- sample(0:min(n, m), 1)
    n_eq <- sample(0:n_active, 1)
    g <- generate_qp(n, m, ms, n_active, n_eq, cond)
    label <- sprintf(
      "problem %d (n %d, m %d, ms %d, %d active, %d equalities)",
      i,
      n,
      m,
      ms,
      n_active,
      n_eq
    )

    res <- solve_checked(g, tol = 1e-12 * cond)
    expect_identical(res$status, "optimal", label = label)
    expect_lte(rel_err(res$x, g$x), 1e-9 * cond, label = label)
    expect_lte(rel_err(res$value, g$value), 1e-9 * cond, label = label)

    tight <- qp_settings(primal_tol = 1e-12)
    res <- solve_checked(g, settings = tight, tol = 1e-12 * cond)
    expect_lte(rel_err(res$x, g$x), 1e-12 * cond, label = label)
    expect_lte(rel_err(res$value, g$value), 1e-12 * cond, label = label)
    expect_lte(rel_err(res$duals, g$duals), 1e-9 * cond, label = label)
    expect_identical(res$active, g$active, label = label)
  }
}
