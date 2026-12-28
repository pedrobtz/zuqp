# The C entry points that exist for the tests (src/zuqp.c lists them): the
# problem as DAQP would be given it, a result built from a made-up DAQP
# outcome, and a solve that keeps what DAQP itself left. Each goes through
# zqp_prepare(), as qp_solve() does.

prepared <- function(problem) {
  zqp_prepare(
    problem$H,
    problem$f,
    problem$A,
    problem$bl,
    problem$bu,
    problem$lower,
    problem$upper,
    binary = problem[["binary"]],
    binary_rows = problem[["binary_rows"]]
  )
}

# qp_solve() with the attribute "daqp": DAQP's unsnapped x, the sides of the
# working set (`lower`), whether equality elimination ran (`reduced`),
# `n_prox`, the setup's flag, and whether a polish was kept (`polished`)
# (src/zqp_result.c). The problem's `binary` and `binary_rows` are passed on.
solve_raw <- function(problem, settings = qp_settings()) {
  zqp_call_solve(prepared(problem), settings, raw = TRUE)
}

# The DAQPProblem src/zqp_pack.c builds: n, m, ms, H, f, A (row-major, flat),
# blower, bupper, sense, the settings as DAQP reads them, and zuqp's own
# has_binary and polish.
daqp_view <- function(problem, settings = qp_settings()) {
  p <- prepared(problem)
  .Call(
    zqp_test_pack,
    p$H,
    p$f,
    p$A,
    p$bl,
    p$bu,
    p$lower,
    p$upper,
    p[["binary"]],
    settings
  )
}

# A zuqp_result built by src/zqp_result.c from a made-up outcome of DAQP's:
# exit flag `code`, point `x`, multipliers `lam`, the working set `active`
# with its sides `lower`, and `n_prox`, for the problem with its binaries
# and `settings` (polish among them).
made_up_result <- function(
  problem,
  code,
  x,
  lam = NULL,
  active = NULL,
  lower = NULL,
  n_prox = 0L,
  settings = qp_settings()
) {
  p <- prepared(problem)
  m <- length(p$lower) + length(p$bl)
  .Call(
    zqp_test_result,
    list(p$H, p$f, p$A, p$bl, p$bu, p$lower, p$upper, p[["binary"]], settings),
    list(
      as.integer(code),
      as.double(x),
      if (is.null(lam)) rep(0, m) else as.double(lam),
      if (is.null(active)) rep(FALSE, m) else active,
      if (is.null(lower)) rep(FALSE, m) else lower,
      as.integer(n_prox)
    )
  )
}

# zuqp#38: the k-th DAQP setup from now, one-shot, a re-solve's or a
# model's, loses work->v as a failed allocation leaves it, through
# src/zqp_run.c's test hook (zqp_daqp_drop_v()); 0 disarms it.
drop_v <- function(k) {
  invisible(.Call(zqp_test_drop_v, as.integer(k)))
}
