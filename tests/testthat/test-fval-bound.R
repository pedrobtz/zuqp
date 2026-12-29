# zuqp#59: fval_bound bounds the caller's objective J(x) = x'Hx/2 + f'x,
# checked by zuqp after the solve. DAQP compared it with its own least
# distance objective, J + f'H^-1 f / 2 or the proximal subproblem's, so a
# feasible problem with its optimum below the bound came back infeasible,
# and the default 1e30 was a real bound at large costs.

test_that("fval_bound is the caller's objective, at the optimum and a bit either side", {
  # Each problem's own optimal value, then the bound at it (kept, the limit
  # accepted), one ulp above (kept) and one below (infeasible, x NA).
  straddle <- function(solve) {
    ref <- solve(qp_settings())
    v <- ref$value
    at <- solve(qp_settings(fval_bound = v))
    above <- solve(qp_settings(fval_bound = v + abs(v) * 2^-52 + 2^-1074))
    below <- solve(qp_settings(fval_bound = v - abs(v) * 2^-52 - 2^-1074))
    list(
      ref = ref$success,
      at = identical(at$x, ref$x) && at$success,
      above = identical(above$x, ref$x) && above$success,
      below = list(below$status, below$success, all(is.na(below$x)))
    )
  }
  want <- list(
    ref = TRUE,
    at = TRUE,
    above = TRUE,
    below = list("infeasible", FALSE, TRUE)
  )
  pd <- function(s) {
    qp_solve(diag(2), c(-10, -10), lower = 0, upper = 1, settings = s)
  }
  zero <- function(s) {
    qp_solve(
      diag(2),
      c(-10, 0),
      lower = c(-5, -5),
      upper = c(0, 5),
      settings = s
    )
  }
  lp <- function(s) {
    qp_solve(NULL, c(1, 1), lower = 1, upper = 5, settings = s)
  }
  semi <- function(s) {
    qp_solve(diag(c(1, 0)), c(-1, 1), lower = -2, upper = 2, settings = s)
  }
  bin <- function(s) {
    qp_solve(
      diag(2),
      c(-10, -10),
      lower = 0,
      upper = 1,
      binary = 1:2,
      settings = s
    )
  }
  model <- function(s) {
    m <- qp_model(NULL, c(1, -1), lower = -2, upper = 2, settings = s)
    qp_solve_model(m)
    qp_update(m, f = c(0.5, -2))
    qp_solve_model(m)
  }
  expect_identical(
    list(
      pd = straddle(pd),
      zero = straddle(zero),
      lp = straddle(lp),
      semi = straddle(semi),
      bin = straddle(bin),
      model = straddle(model)
    ),
    list(
      pd = want,
      zero = want,
      lp = want,
      semi = want,
      bin = want,
      model = want
    )
  )
})

test_that("the default fval_bound bounds nothing, at any scale", {
  # The review's cases: each was infeasible at the defaults and with Inf.
  big <- qp_solve(matrix(1), 0, lower = 2e15)
  costs <- qp_solve(diag(2), c(1e16, -1e16), lower = -1, upper = 1)
  lp <- qp_solve(NULL, 1e16 * c(1, 1), lower = 1, upper = 5)
  inf <- qp_solve(
    matrix(1),
    0,
    lower = 2e15,
    settings = qp_settings(fval_bound = Inf)
  )
  fe <- qp_solve_quadprog(matrix(1), 0, matrix(1), 2e15)
  m <- qp_model(
    NULL,
    c(1, -1),
    lower = c(-2, -2),
    upper = c(2, 2),
    settings = qp_settings(fval_bound = 5)
  )
  qp_solve_model(m)
  qp_update(m, f = c(0, 0))
  upd <- qp_solve_model(m)
  expect_identical(
    list(
      big = list(big$status, big$x),
      costs = list(costs$status, costs$x),
      lp = list(lp$status, lp$x),
      inf = list(inf$status, inf$x),
      fe = fe$solution,
      upd = upd$success
    ),
    list(
      big = list("optimal", 2e15),
      costs = list("optimal", c(-1, 1)),
      lp = list("optimal", c(1, 1)),
      inf = list("optimal", 2e15),
      fe = 2e15,
      upd = TRUE
    )
  )
})
