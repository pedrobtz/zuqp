#' Settings for DAQP
#'
#' Every field of DAQP's `DAQPSettings` at the bundled release, under DAQP's
#' name and with the default `daqp_default_settings()` gives it (design
#' section 5), and one setting of zuqp's own, `polish`. The first eleven are
#' the ones most problems need; the rest tune DAQP's numerics.
#'
#' Three defaults differ from what a quadprog user might expect:
#' `eps_prox = -1e-6` means *automatic* proximal regularisation of a singular
#' `H` (a positive value forces it, `0` turns it off); `time_limit = 0` means
#' no limit (`Inf` is taken as `0`); and `iter_limit` counts as DAQP counts:
#' a solve that reports `k` iterations needs `iter_limit` of at least `k + 1`,
#' and stops with status `"iteration_limit"` otherwise.
#'
#' The defaults are those of the code, `daqp_default_settings()` in DAQP's
#' `src/api.c`, which the package's tests read from C. DAQP's settings page
#' gives `progress_tol` as `1e-6`; the code uses `1e-14`
#' ([zuqp#21](https://github.com/pedrobtz/zuqp/issues/21)).
#'
#' @section Semidefinite problems and polish:
#' A singular `H`, and a linear program (`H = NULL`), are solved by
#' proximal-point iterations, which DAQP stops on an absolute test: on a
#' problem whose terms are small the solution can be further from the optimum
#' than `primal_tol`. `polish = TRUE` then solves the KKT system of the final
#' working set once more, with the original `H`: the free variables and the
#' multipliers of the active rows, with every active bound held at its side.
#' The polished point replaces DAQP's only when it is still feasible to
#' within `primal_tol`, its multipliers have their sides' signs, and its KKT
#' residual is no larger; otherwise the result is DAQP's own. It is applied
#' to every successful solve without binary constraints, costs time cubic in
#' the number of free variables and active rows, and is never applied after
#' a branch and bound, whose final working set is not the solution's (D16,
#' D20).
#'
#' @param primal_tol Tolerance on constraint violation: a constraint is
#'   satisfied when it is violated by at most this much. A number, at
#'   least 0.
#' @param dual_tol Tolerance on the sign of a multiplier. A number, at
#'   least 0.
#' @param iter_limit The iteration at which a solve stops with status
#'   `"iteration_limit"`; in a branch and bound it bounds each relaxation,
#'   not the tree. A whole number from 1 to `.Machine$integer.max`.
#' @param time_limit Seconds after which a solve stops with status
#'   `"time_limit"`, checked every 32 iterations, and in a branch and bound
#'   every 32 nodes, where a limit reached with an integer-feasible point is
#'   the status `"feasible"`; `0` or `Inf` for no limit. A number, at least
#'   0.
#' @param eps_prox Proximal regularisation of a singular `H`: negative for
#'   automatic, with `abs(eps_prox)` as its size, which regularises a
#'   singular `H` only; `0` for none, so that a singular `H` is refused at
#'   setup (`zuqp_setup_error`, status `"nonconvex"`); positive to
#'   regularise every solve, a positive definite `H` included. A linear
#'   program is always solved by proximal-point iterations. zuqp makes an
#'   automatic one positive for a QP whose every variable is boxed and
#'   whose costs dwarf `H` (see [qp_solve()], "Exactness"). A finite
#'   number.
#' @param eq_reduction Elimination of equality constraints before the
#'   solve: `0` when DAQP judges it worthwhile, `1` always, `-1` never.
#' @param rel_subopt,abs_subopt Relative and absolute suboptimality a
#'   branch and bound may accept when it prunes: it stops at a point whose
#'   objective is within `abs_subopt + rel_subopt * abs(J)` of the optimum,
#'   `J` the incumbent's objective in the caller's terms, in fewer nodes, and
#'   reports it `"optimal"`. Numbers, at least 0.
#' @param fval_bound An upper bound on the objective `J(x) = x'Hx/2 + f'x`,
#'   in the caller's terms: a result whose `J` is above it is
#'   `"infeasible"`, with `x` `NA` and `success = FALSE`; at the bound itself
#'   it stands. zuqp checks it on the point found, after the solve, so it
#'   does not prune a branch and bound. A number or `Inf`, the default, no
#'   bound; `Inf` is stored as DAQP's infinity, `1e30`, and any value from
#'   `1e30` up is no bound.
#' @param presolve Whether to presolve a problem with binary constraints: `1`
#'   or `TRUE`, `0` or `FALSE`. A model with binary constraints is presolved
#'   again at each update.
#' @param polish zuqp's own: whether to polish a solution by solving the KKT
#'   system of its working set with the original `H` (see "Semidefinite
#'   problems and polish"). `TRUE` or `FALSE`.
#' @param zero_tol What DAQP treats as zero. A number, at least 0.
#' @param pivot_tol,sing_tol,refactor_tol Pivot thresholds of DAQP's LDL
#'   factorisation: below `pivot_tol` a constraint may be swapped out, below
#'   `sing_tol` the working set is singular, below `refactor_tol` it is
#'   factorised again. Numbers, at least 0.
#' @param progress_tol The least decrease of the objective that counts as
#'   progress, for DAQP's cycling guard. A number, at least 0.
#' @param cycle_tol Iterations without progress before DAQP treats the solve
#'   as cycling. A whole number from 0 to `.Machine$integer.max`.
#' @param eta_prox Tolerance of the proximal-point iterations, whose stop
#'   bounds the stationarity residual by it: negative for automatic. A
#'   finite number. DAQP's automatic value is `1e-6`, or `0.1 * dual_tol`
#'   when `dual_tol` is not its default and that is smaller, and it is
#'   absolute. For a QP whose costs are all below 1 in size, zuqp passes
#'   DAQP that value times `max(abs(f))` instead, so that the stop is
#'   relative to the costs; times `1e-10 * max(abs(diag(H)))` times the
#'   largest finite bound of a variable (or 1) when that is larger, so that
#'   rounding in `H x` cannot keep the stop out of reach; and leaves it to
#'   DAQP when that is 1 or more (#42). An LP's costs are scaled instead.
#'   A value you set is used as it is.
#' @param rho_soft,w_soft Quadratic and linear weights of soft constraints,
#'   which zuqp does not yet expose: `rho_soft` a number above 0, `w_soft` at
#'   least 0.
#'
#' @returns A list of class `zuqp_settings`: the 19 fields in
#'   `DAQPSettings`'s order, integers for `cycle_tol`, `iter_limit`,
#'   `eq_reduction` and `presolve` and doubles for the rest, then `polish`, a
#'   logical.
#' @export
#' @examples
#' qp_settings()$primal_tol
#' qp_settings(iter_limit = 50, time_limit = Inf)$time_limit
#' qp_settings(primal_tol = 1e-12, polish = TRUE)$polish
qp_settings <- function(
  primal_tol = 1e-6,
  dual_tol = 1e-12,
  iter_limit = 10000L,
  time_limit = 0,
  eps_prox = -1e-6,
  eq_reduction = 0L,
  rel_subopt = 0,
  abs_subopt = 0,
  fval_bound = Inf,
  presolve = 1L,
  polish = FALSE,
  zero_tol = 1e-11,
  pivot_tol = 1e-8,
  progress_tol = 1e-14,
  cycle_tol = 10L,
  eta_prox = -1,
  rho_soft = 1e-6,
  sing_tol = 3.7e-11,
  refactor_tol = 1e-9,
  w_soft = 0
) {
  # With no argument, the defaults, checked once when zuqp is built
  # (zuqp#33): built afresh, they cost about 30 µs a call.
  if (nargs() == 0L) {
    return(zqp_settings_cache)
  }
  zqp_check_settings(
    list(
      primal_tol = primal_tol,
      dual_tol = dual_tol,
      zero_tol = zero_tol,
      pivot_tol = pivot_tol,
      progress_tol = progress_tol,
      cycle_tol = cycle_tol,
      iter_limit = iter_limit,
      fval_bound = fval_bound,
      eps_prox = eps_prox,
      eta_prox = eta_prox,
      rho_soft = rho_soft,
      rel_subopt = rel_subopt,
      abs_subopt = abs_subopt,
      sing_tol = sing_tol,
      refactor_tol = refactor_tol,
      time_limit = time_limit,
      w_soft = w_soft,
      eq_reduction = eq_reduction,
      presolve = presolve,
      polish = polish
    ),
    call = sys.call()
  )
}

# The fields of DAQPSettings at v0.12.1 (types.h), in its order, with what
# each may hold: "tol" a finite double at least 0, "positive" one above 0,
# "real" any finite double, "bound" a finite double or Inf (then DAQP_INF),
# "time" a double at least 0 or Inf (then 0), "count0" and "count1" a whole
# number from 0 or 1 to .Machine$integer.max, "reduction" -1, 0 or 1, and
# "flag" 0 or 1, TRUE or FALSE. src/zqp_pack.c reads them by name.
zqp_setting_kinds <- c(
  primal_tol = "tol",
  dual_tol = "tol",
  zero_tol = "tol",
  pivot_tol = "tol",
  progress_tol = "tol",
  cycle_tol = "count0",
  iter_limit = "count1",
  fval_bound = "bound",
  eps_prox = "real",
  eta_prox = "real",
  rho_soft = "positive",
  rel_subopt = "tol",
  abs_subopt = "tol",
  sing_tol = "tol",
  refactor_tol = "tol",
  time_limit = "time",
  w_soft = "tol",
  eq_reduction = "reduction",
  presolve = "flag"
)

# The fields of a zuqp_settings list: DAQPSettings's, then zuqp's own
# `polish`, which is not DAQP's (design section 5, D20), so src/zqp_pack.c
# reads it apart from the table of DAQP's fields.
zqp_settings_names <- c(names(zqp_setting_kinds), "polish")

# DAQP's infinity, DAQP_INF in constants.h.
zqp_daqp_inf <- 1e30

# `values`, a list named as zqp_settings_names, checked and given the types C
# reads: an integer for the counts and choices, a double for the rest, and a
# logical for `polish`.
zqp_check_settings <- function(values, call = NULL) {
  out <- vector("list", length(zqp_settings_names))
  names(out) <- zqp_settings_names
  for (name in names(zqp_setting_kinds)) {
    out[[name]] <- zqp_check_setting(
      values[[name]],
      name,
      zqp_setting_kinds[[name]],
      call
    )
  }
  polish <- values[["polish"]]
  if (
    !is.logical(polish) ||
      is.object(polish) ||
      length(polish) != 1 ||
      is.na(polish)
  ) {
    zqp_invalid("`polish` must be TRUE or FALSE.", call = call)
  }
  out[["polish"]] <- as.vector(polish)
  class(out) <- "zuqp_settings"
  out
}

zqp_check_setting <- function(v, name, kind, call) {
  bad <- function(what) {
    zqp_invalid(sprintf("`%s` must be %s.", name, what), call = call)
  }
  if (kind == "flag" && is.logical(v) && length(v) == 1 && !is.na(v)) {
    return(as.integer(v))
  }
  if (!is.numeric(v) || is.object(v) || length(v) != 1 || is.na(v)) {
    bad("a single number, not NA")
  }
  v <- as.double(v)
  switch(
    kind,
    tol = if (!is.finite(v) || v < 0) bad("a finite number, at least 0"),
    positive = if (!is.finite(v) || v <= 0) bad("a finite number above 0"),
    real = if (!is.finite(v)) bad("a finite number"),
    bound = {
      if (v == -Inf) {
        bad("a finite number or Inf")
      }
      if (v == Inf) v <- zqp_daqp_inf
    },
    time = {
      if (v < 0) {
        bad("a number, at least 0, or Inf for no limit")
      }
      if (v == Inf) v <- 0
    },
    count0 = ,
    count1 = {
      least <- if (kind == "count0") 0 else 1
      if (
        !is.finite(v) ||
          v != trunc(v) ||
          v < least ||
          v > .Machine$integer.max
      ) {
        bad(sprintf(
          "a whole number from %d to .Machine$integer.max",
          as.integer(least)
        ))
      }
      return(as.integer(v))
    },
    reduction = {
      if (!(v %in% c(-1, 0, 1))) {
        bad("-1, 0 or 1")
      }
      return(as.integer(v))
    },
    flag = {
      if (!(v %in% c(0, 1))) {
        bad("0, 1, TRUE or FALSE")
      }
      return(as.integer(v))
    }
  )
  v
}

# qp_settings() with no argument: its defaults, checked when zuqp is built
# (zuqp#33). Not `zqp_default_settings`, which is a registered .Call routine.
# zqp_settings_arg() takes a list identical() to it without checking it
# again.
zqp_settings_cache <- zqp_check_settings(
  lapply(formals(qp_settings), eval, envir = baseenv())
)
