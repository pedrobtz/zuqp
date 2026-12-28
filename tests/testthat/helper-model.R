# Models (design section 7), for test-model.R and test-model-state.R. The
# oracle for a warm solve is the cold qp_solve() of the same problem, with
# the warm solution's KKT residuals: updated() is the problem a cold solve is
# given after the same updates, warm_cold_diff() the comparison.

# qp_model() of a problem written as a list (qp_problem()).
model_of <- function(problem, settings = qp_settings()) {
  qp_model(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    settings = settings
  )
}

# qp_solve() of the same list, without the KKT check of solve_checked():
# warm_cold_diff() checks the warm solution's instead.
cold_of <- function(problem, settings = qp_settings()) {
  qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    settings = settings
  )
}

# The problem after qp_update(m, ...) with the named list `changes`: each
# argument given replaces that part of the problem, and the rest stays.
updated <- function(problem, changes) {
  for (name in names(changes)) {
    problem[name] <- list(changes[[name]])
  }
  problem
}

# qp_update() with the named list `changes`.
update_with <- function(m, changes) {
  do.call(qp_update, c(list(m), changes))
}

# How a warm solve differs from the cold solve of the same problem, as text,
# character() when they agree: the status and success; for a success, x and
# value to `tol` relative (rel_err()), the duals to `dual_tol`, and the warm
# solution's own KKT residuals (helper-kkt.R); without one, whether each has
# a point.
warm_cold_diff <- function(
  problem,
  warm,
  cold,
  tol = 1e-8,
  dual_tol = 1e-6,
  primal_tol = 1e-6
) {
  out <- character()
  if (!identical(warm$status, cold$status)) {
    out <- c(out, sprintf("status %s, cold %s", warm$status, cold$status))
  }
  if (!identical(warm$success, cold$success)) {
    out <- c(out, sprintf("success %s, cold %s", warm$success, cold$success))
  }
  if (isTRUE(warm$success) && isTRUE(cold$success)) {
    err <- c(
      x = rel_err(warm$x, cold$x),
      value = rel_err(warm$value, cold$value)
    )
    for (field in names(err)[err > tol]) {
      out <- c(out, sprintf("%s off by %g", field, err[[field]]))
    }
    if (rel_err(warm$duals, cold$duals) > dual_tol) {
      out <- c(
        out,
        sprintf("duals off by %g", rel_err(warm$duals, cold$duals))
      )
    }
    k <- kkt_residuals(problem, warm$x, warm$duals)
    if (k$stationarity > tol || k$complementarity > tol) {
      out <- c(
        out,
        sprintf(
          "KKT: stationarity %g, complementarity %g",
          k$stationarity,
          k$complementarity
        )
      )
    }
    if (k$infeasibility > primal_tol) {
      out <- c(out, sprintf("KKT: infeasibility %g", k$infeasibility))
    }
  } else if (!identical(anyNA(warm$x), anyNA(cold$x))) {
    out <- c(out, "one has a point and the other not")
  }
  out
}

# The updates of one kind for `problem` (from random_convex_qp(), which
# keeps its feasible point x0), drawn under the caller's seed. Each keeps x0
# feasible, every side that was infinite infinite, and every equality an
# equality, so a model takes it:
#
# * "f": a new linear term;
# * "bounds": new lower and upper sides about x0;
# * "rows": new sides of A's rows about A x0, the equalities through it;
# * "H": a new positive definite H;
# * "A": the inequality rows of A moved, the equalities' kept, and the
#   inequalities' sides recentred on the moved rows.
random_update <- function(problem, kind) {
  n <- length(problem$x0)
  x0 <- problem$x0
  switch(
    kind,
    f = list(f = 3 * stats::rnorm(n)),
    bounds = {
      lower <- x0 - stats::runif(n, 0.05, 1)
      upper <- x0 + stats::runif(n, 0.05, 1)
      lower[is.infinite(problem$lower)] <- -Inf
      upper[is.infinite(problem$upper)] <- Inf
      list(lower = lower, upper = upper)
    },
    rows = random_sides(
      problem$bl,
      problem$bu,
      as.vector(problem$A %*% x0)
    ),
    H = {
      M <- matrix(stats::rnorm(n * n), n)
      H <- crossprod(M) + diag(n)
      H[upper.tri(H)] <- t(H)[upper.tri(H)]
      list(H = H)
    },
    A = {
      A <- problem$A
      ineq <- problem$bl != problem$bu
      A[ineq, ] <- A[ineq, ] +
        0.3 * matrix(stats::rnorm(sum(ineq) * n), sum(ineq))
      sides <- random_sides(problem$bl, problem$bu, as.vector(A %*% x0))
      eq <- !ineq
      sides$bl[eq] <- problem$bl[eq]
      sides$bu[eq] <- problem$bu[eq]
      c(list(A = A), sides)
    }
  )
}

# New sides about the row values `at`: an equality (bl == bu) through `at`,
# an infinite side kept infinite, a finite one within 0.05 to 1 of `at`.
random_sides <- function(bl, bu, at) {
  r <- length(at)
  eq <- bl == bu
  new_bl <- at - stats::runif(r, 0.05, 1)
  new_bu <- at + stats::runif(r, 0.05, 1)
  new_bl[is.infinite(bl)] <- -Inf
  new_bu[is.infinite(bu)] <- Inf
  new_bl[eq] <- new_bu[eq] <- at[eq]
  list(bl = new_bl, bu = new_bu)
}

# k updates of `kinds`, in turn, on `n_problems` random problems; the
# differences from the cold solves, the statuses seen, and how often a
# solution moved, which shows the updates reached DAQP.
warm_cold_sequence <- function(kinds, n_problems = 4, k = 6, n_eq = 1) {
  diffs <- character()
  statuses <- character()
  moved <- 0
  for (i in seq_len(n_problems)) {
    n <- sample(3:7, 1)
    r <- sample(2:6, 1)
    p <- random_convex_qp(n, r, n_eq = n_eq)
    m <- model_of(p)
    before <- qp_solve_model(m)
    first <- warm_cold_diff(p, before, cold_of(p))
    diffs <- c(diffs, if (length(first)) paste(i, 0, first))
    for (j in seq_len(k)) {
      changes <- random_update(p, kinds[[(j - 1) %% length(kinds) + 1]])
      update_with(m, changes)
      p <- updated(p, changes)
      warm <- qp_solve_model(m)
      d <- warm_cold_diff(p, warm, cold_of(p))
      diffs <- c(diffs, if (length(d)) paste(i, j, d))
      statuses <- c(statuses, warm$status)
      if (
        !anyNA(warm$x) && !anyNA(before$x) && rel_err(warm$x, before$x) > 1e-6
      ) {
        moved <- moved + 1
      }
      before <- warm
    }
  }
  list(diffs = diffs, statuses = statuses, moved = moved)
}

# min 1/2 |x|^2 - x1 - x2 on [0, 2]^2 with -1 <= x1 + x2 <= 3: x = (1, 1).
seq_problem <- function() {
  qp_problem(
    diag(2),
    c(-1, -1),
    A = matrix(1, 1, 2),
    bl = -1,
    bu = 3,
    lower = c(0, 0),
    upper = c(2, 2)
  )
}

# Two models of the same problem: one for the sequence, the other a control
# that is given only what the first should keep. Once both are solved the
# same number of times, a model left as it was gives the control's result to
# the bit, iterations included.
twin_models <- function(problem, settings = qp_settings()) {
  list(m = model_of(problem, settings), control = model_of(problem, settings))
}

# The models zuqp has made and freed in this process, from counters in
# src/zqp_model.c: c(made, freed).
model_counts <- function() {
  .Call(zqp_test_model_counts)
}

# The settings a model's workspace reads (src/zqp_model.c), as
# daqp_view()'s `settings`: eta_prox among them, formed again on updates
# (zuqp#42).
model_settings <- function(m) {
  .Call(zqp_test_model_settings, m$ptr)
}

# Fails the k-th allocation of the next model qp_model() makes, through
# src/zqp_model_run.c's test hook; 0 disarms it.
fail_model_alloc <- function(k) {
  invisible(.Call(zqp_test_model_fail_alloc, as.integer(k)))
}
