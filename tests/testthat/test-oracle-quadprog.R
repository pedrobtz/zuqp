# qp_solve() against quadprog::solve.QP() (design section 14, roadmap Stage
# 2): random strictly convex problems with a known feasible point, with
# bounds, two-sided and one-sided rows and equalities, translated into
# solve.QP()'s form by to_quadprog(). x and the objective agree to 1e-8
# relative (to the larger of 1 and the reference's size), and every
# solution passes its KKT residuals (solve_checked()).

test_that("x and value match solve.QP() on random strictly convex problems", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20261227)
  for (i in 1:150) {
    n <- sample(2:25, 1)
    r <- sample(0:30, 1)
    p <- random_convex_qp(n, r, n_eq = sample(0:min(3, r, n - 1), 1))
    res <- solve_checked(p)
    q <- to_quadprog(p)
    sol <- quadprog::solve.QP(q$Dmat, q$dvec, q$Amat, q$bvec, q$meq)
    label <- sprintf("problem %d (n = %d, %d rows)", i, n, r)
    expect_identical(res$status, "optimal", label = label)
    expect_lte(rel_err(res$x, sol$solution), 1e-8, label = label)
    expect_lte(rel_err(res$value, sol$value), 1e-8, label = label)
  }
})

test_that("the duals are solve.QP()'s Lagrangian in zuqp's signs", {
  # A second opinion on the duals beyond the KKT residuals: quadprog's
  # multipliers mapped back column by column (helper-problems.R), signed
  # for inequalities and up to sign for equalities (D16).
  skip_if_not_installed("quadprog")
  withr::local_seed(20261228)
  for (i in 1:60) {
    n <- sample(2:15, 1)
    r <- sample(1:20, 1)
    p <- random_convex_qp(n, r, n_eq = sample(0:min(2, r, n - 1), 1))
    res <- solve_checked(p)
    q <- to_quadprog(p)
    sol <- quadprog::solve.QP(q$Dmat, q$dvec, q$Amat, q$bvec, q$meq)
    d <- quadprog_duals(q, sol)
    label <- sprintf("problem %d", i)
    ineq <- !q$equality
    expect_lte(rel_err(res$duals[ineq], d[ineq]), 1e-8, label = label)
    expect_lte(
      rel_err(abs(res$duals[q$equality]), abs(d[q$equality])),
      1e-8,
      label = label
    )
  }
})

test_that("some constraints are active, so the comparison reaches the working set", {
  # The problems are built so that constraints bind; if none did, the tests
  # above would compare unconstrained minima only.
  withr::local_seed(20261227)
  active <- 0
  for (i in 1:20) {
    p <- random_convex_qp(10, 10, n_eq = 1)
    active <- active + sum(solve_checked(p)$active)
  }
  expect_gt(active, 40)
})
