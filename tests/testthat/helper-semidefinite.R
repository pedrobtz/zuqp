# Oracles for semidefinite problems and LPs (design sections 6 and 8, D20),
# for test-semidefinite.R, test-binary.R and test-limits.R.

# zuactglm's penalised inner problem (its design D16),
#
#   min 1/2 b'Hb - g'b + sum(lasso * |b|) + 1/2 sum(ridge * b^2)
#   s.t. lo <= b <= hi,
#
# and its brute-force oracle, ported from zuactglm's
# tests/testthat/helper-inner-oracle.R (MIT, the same author): every pattern
# of per-coordinate states (at its lower bound, at its upper bound, exactly
# zero, free positive, free negative), the reduced quadratic solved for the
# free coordinates, the pattern-consistent feasible solutions kept, and the
# one with the smallest objective returned. Exact for small k. The one change
# is that a state at an infinite bound is never generated, where zuactglm's
# loop generates it and skips it: the same patterns are solved, in fewer
# iterations.
inner_oracle <- function(H, g, lasso, ridge, lo, hi) {
  k <- length(g)
  states <- lapply(seq_len(k), function(j) {
    c(
      if (is.finite(lo[[j]])) "lo",
      if (is.finite(hi[[j]])) "hi",
      "zero",
      "pos",
      "neg"
    )
  })
  grid <- as.matrix(expand.grid(states, stringsAsFactors = FALSE))
  best <- Inf
  best_beta <- rep(NA_real_, k)
  obj <- function(b) {
    0.5 *
      sum(b * (H %*% b)) -
      sum(g * b) +
      sum(lasso * abs(b)) +
      0.5 * sum(ridge * b^2)
  }
  for (r in seq_len(nrow(grid))) {
    st <- grid[r, ]
    beta <- numeric(k)
    beta[st == "lo"] <- lo[st == "lo"]
    beta[st == "hi"] <- hi[st == "hi"]
    free <- which(st %in% c("pos", "neg"))
    if (length(free)) {
      s <- ifelse(st[free] == "pos", 1, -1)
      HF <- H[free, free, drop = FALSE]
      diag(HF) <- diag(HF) + ridge[free]
      # Coordinates held at a non-zero bound move to the right-hand side.
      rhs <- g[free] -
        lasso[free] * s -
        as.vector(H[free, -free, drop = FALSE] %*% beta[-free])
      beta[free] <- solve(HF, rhs)
      # pattern consistency: signs and bounds
      if (
        any(sign(beta[free]) != s) ||
          any(beta[free] < lo[free]) ||
          any(beta[free] > hi[free])
      ) {
        next
      }
    }
    if (any(beta < lo - 1e-12) || any(beta > hi + 1e-12)) {
      next
    }
    v <- obj(beta)
    if (!is.finite(v)) {
      next
    }
    if (v < best) {
      best <- v
      best_beta <- beta
    }
  }
  list(beta = best_beta, objective = best)
}

# zuactglm's inner-problem cases (its tests/testthat/test-inner.R), each with
# the H it draws, in its order, under its seed.
inner_cases <- function() {
  withr::local_seed(2026)
  cases <- list(
    # plain lasso
    list(
      g = c(3, -4, 1, 0.5, -2, 1.5),
      la = c(1, 1, 0.5, 0.2, 0, 1),
      ri = rep(0, 6),
      lo = rep(-Inf, 6),
      hi = rep(Inf, 6)
    ),
    # lasso with a rare-level (small) penalty weight and ridge mix
    list(
      g = c(2, -1, 0.5, 4, 3, -3),
      la = c(0.2, 2, 0, 1, 0.5, 1.5),
      ri = c(0, 0, 0.5, 0.3, 0, 0.2),
      lo = rep(-Inf, 6),
      hi = rep(Inf, 6)
    ),
    # box bounds
    list(
      g = c(5, -5, 0.1, 2, -1),
      la = rep(0, 5),
      ri = rep(0.1, 5),
      lo = c(-1, -Inf, 0, -2, -Inf),
      hi = c(Inf, 2, Inf, Inf, 0.5)
    ),
    # sign bounds with lasso
    list(
      g = c(-3, 2, 1, -1),
      la = c(0.5, 0.5, 0.3, 0.2),
      ri = c(0, 0, 0, 0),
      lo = c(0, -Inf, 0, -Inf),
      hi = c(Inf, 0, Inf, 0)
    ),
    # non-zero bounds that bind while coupled free coordinates move
    list(
      g = c(-200, 10, 5, 150),
      la = c(0, 0, 0.5, 0),
      ri = rep(0, 4),
      lo = c(-1, -Inf, -Inf, -Inf),
      hi = c(Inf, Inf, Inf, 2)
    )
  )
  for (i in seq_along(cases)) {
    p <- length(cases[[i]]$g)
    X <- matrix(stats::rnorm(30 * p), 30, p)
    cases[[i]]$H <- crossprod(X) + diag(p) * 0.1
  }
  cases
}

# The inner problem as a QP in the split form b = p - q, p, q >= 0, which
# zuactglm writes (design section 8): z = (p, q), H = [K -K; -K K] with
# K = H + diag(ridge), a singular H, and f = (lasso - g, lasso + g). The box
# lo <= b <= hi is either bounds on p and q (p in [max(lo, 0), max(hi, 0)],
# q in [max(-hi, 0), max(-lo, 0)], which give the same b), or, with `rows`,
# the rows lo <= p - q <= hi beside p, q >= 0. `scale` multiplies H, g,
# lasso and ridge, which leaves the solution as it is.
inner_split <- function(case, scale = 1, rows = FALSE) {
  k <- length(case$g)
  K <- scale * (case$H + diag(case$ri, k))
  H <- rbind(cbind(K, -K), cbind(-K, K))
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  f <- scale * c(case$la - case$g, case$la + case$g)
  if (rows) {
    qp_problem(
      H,
      f,
      A = cbind(diag(k), -diag(k)),
      bl = case$lo,
      bu = case$hi,
      lower = 0
    )
  } else {
    qp_problem(
      H,
      f,
      lower = c(pmax(case$lo, 0), pmax(-case$hi, 0)),
      upper = c(pmax(case$hi, 0), pmax(-case$lo, 0))
    )
  }
}

# b = p - q from a split-form solution.
inner_beta <- function(x) {
  k <- length(x) / 2
  x[seq_len(k)] - x[k + seq_len(k)]
}

# How b from a split-form solve differs from the oracle's, as text,
# character() when it agrees: b to `tol` relative (rel_err()), and its zero,
# lower-bound and upper-bound patterns exactly, as zuactglm asserts them.
inner_diff <- function(beta, case, ora, tol = 1e-9) {
  out <- character()
  if (anyNA(beta) || rel_err(beta, ora$beta) > tol) {
    out <- c(out, sprintf("b off by %g", rel_err(beta, ora$beta)))
  }
  if (!identical(beta == 0, ora$beta == 0)) {
    out <- c(out, "zero pattern")
  }
  if (!identical(beta == case$lo, ora$beta == case$lo)) {
    out <- c(out, "lower-bound pattern")
  }
  if (!identical(beta == case$hi, ora$beta == case$hi)) {
    out <- c(out, "upper-bound pattern")
  }
  out
}

# The optimum of the LP min f'x s.t. lower <= x <= upper, bl <= A x <= bu,
# by enumerating its vertices: every choice of n constraints, from the finite
# sides, whose rows are independent, solved for the point where they hold
# with equality; the feasible ones kept, and the best returned. Exact for a
# bounded LP with few constraints, and independent of zuqp: list(x, value),
# or NULL when no vertex is feasible.
lp_vertex_optimum <- function(problem, tol = 1e-9) {
  f <- problem$f
  n <- length(f)
  A <- problem$A
  r <- if (is.null(A)) 0L else nrow(A)
  side <- function(v, len, default) {
    if (is.null(v)) rep(default, len) else rep_len(as.vector(v), len)
  }
  rows <- rbind(diag(n), A)
  lo <- c(side(problem$lower, n, -Inf), side(problem$bl, r, -Inf))
  up <- c(side(problem$upper, n, Inf), side(problem$bu, r, Inf))
  # One candidate equation per finite side.
  eq_rows <- rbind(
    rows[is.finite(lo), , drop = FALSE],
    rows[is.finite(up), , drop = FALSE]
  )
  eq_rhs <- c(lo[is.finite(lo)], up[is.finite(up)])
  best <- NULL
  if (nrow(eq_rows) < n) {
    return(NULL)
  }
  picks <- utils::combn(nrow(eq_rows), n)
  for (j in seq_len(ncol(picks))) {
    S <- picks[, j]
    M <- eq_rows[S, , drop = FALSE]
    if (abs(det(M)) < 1e-12) {
      next
    }
    x <- solve(M, eq_rhs[S])
    v <- as.vector(rows %*% x)
    scale <- max(1, abs(v))
    if (any(v < lo - tol * scale) || any(v > up + tol * scale)) {
      next
    }
    value <- sum(f * x)
    if (is.null(best) || value < best$value) {
      best <- list(x = x, value = value)
    }
  }
  best
}

# A convex QP with a positive semidefinite H of rank `rank` < n and a known
# optimum, from its KKT conditions: a point x0, `n_active` of its bounds and
# rows active with multipliers of the right sign (bounds then rows, zuqp's
# signs, D16), f chosen so that H x0 + f + duals[1:n] + t(A) duals[-(1:n)] =
# 0, and every inactive side at a gap. KKT holds at x0 with `duals0`, so x0
# is optimal and `value` is the optimum; x0 need not be the only optimal
# point, as H is singular. Randomness is R's: call it under
# withr::local_seed().
psd_known_qp <- function(n, rank, r, n_active) {
  M <- matrix(stats::rnorm(rank * n), rank)
  H <- crossprod(M)
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  A <- matrix(stats::rnorm(r * n), r)
  x0 <- stats::rnorm(n)
  rows <- as.vector(A %*% x0)
  m <- n + r
  at <- c(x0, rows)
  act <- sort(sample.int(m, n_active))
  upper_side <- stats::runif(m) < 0.5
  duals <- numeric(m)
  duals[act] <- ifelse(upper_side[act], 1, -1) * stats::runif(n_active, 0.5, 2)
  gap <- stats::runif(m, 0.2, 1)
  lo <- at - gap
  up <- at + gap
  lo[act[!upper_side[act]]] <- at[act[!upper_side[act]]]
  up[act[upper_side[act]]] <- at[act[upper_side[act]]]
  f <- -as.vector(H %*% x0) -
    duals[seq_len(n)] -
    as.vector(crossprod(A, duals[n + seq_len(r)]))
  p <- qp_problem(
    H,
    f,
    A = A,
    bl = lo[n + seq_len(r)],
    bu = up[n + seq_len(r)],
    lower = lo[seq_len(n)],
    upper = up[seq_len(n)]
  )
  p$x0 <- x0
  p$duals0 <- duals
  p$value <- 0.5 * sum(x0 * (H %*% x0)) + sum(f * x0)
  p
}
