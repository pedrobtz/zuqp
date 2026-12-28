#' A model for a sequence of nearby problems
#'
#' `qp_model()` sets DAQP up once for a problem of [qp_solve()]'s form and
#' keeps its workspace. [qp_update()] then changes `f`, the bounds, the sides
#' of the rows, `H` or `A` in place, and [qp_solve_model()] solves the problem
#' the model holds, starting from the working set the last solve left: after a
#' small change DAQP usually needs a few iterations (design section 7). This
#' warm start is the case zuqp is built to make fast.
#'
#' A model is a list of class `zuqp_model` around an external pointer to
#' DAQP's workspace, which C owns and frees when the last copy of the model
#' is garbage collected. Copies of a model (`m2 <- m`) share the workspace:
#' an update through one is seen by every copy, and there is no copy
#' function. A model does not survive [saveRDS()] or [save()]: one restored
#' from a file has no workspace, and every function given it raises an
#' error of class `zuqp_invalid_model` (a `zuqp_invalid_argument`); build it
#' again with `qp_model()`.
#'
#' What a model keeps for its life:
#'
#' * its dimensions: `qp_update()` takes `H`, `A` and the vectors only at the
#'   sizes the model was made with;
#' * which bounds and rows are equalities (equal sides): an update that
#'   would make an equality an inequality, or the reverse, is refused, as
#'   keeping them is what keeps the warm start valid;
#' * which bounds and rows are binary (`binary`, `binary_rows`): an update
#'   may move their sides, which must stay finite, and DAQP presolves the
#'   problem again when `presolve` is on;
#' * whether it is a linear program: a model made with `H = NULL` takes no
#'   update of `H` (DAQP cannot add one,
#'   [zuqp#19](https://github.com/pedrobtz/zuqp/issues/19));
#' * its settings, `x`'s names (from `colnames(H)`, else `names(f)`), and
#'   that it is not equality-reduced unless `settings` has
#'   `eq_reduction = 1`.
#'
#' `qp_model()` validates its arguments as `qp_solve()` does, and raises the
#' same errors: `zuqp_invalid_argument` for invalid input,
#' `zuqp_setup_error` when DAQP refuses the problem for a reason other than
#' infeasibility, and `zuqp_alloc_error` when the model's memory or DAQP's
#' cannot be allocated. A problem DAQP finds infeasible as it sets it up (such as
#' `0 x = 1`) still makes a model: its solves report `"infeasible"` until an
#' update DAQP accepts.
#'
#' @inheritParams qp_solve
#' @param f The linear term, a vector of length `n`, or `NULL` for zero. A
#'   model made with `f = NULL` takes later updates of `f`.
#'
#' @returns A list of class `zuqp_model`, to pass to [qp_update()] and
#'   [qp_solve_model()].
#' @seealso [qp_update()], [qp_solve_model()].
#' @export
#' @examples
#' # Three assets, weights that sum to one, each between 0 and 0.6, solved
#' # for a sequence of expected returns.
#' Sigma <- matrix(c(0.040, 0.006, 0.004,
#'                   0.006, 0.090, 0.010,
#'                   0.004, 0.010, 0.160), nrow = 3)
#' mu <- c(0.05, 0.08, 0.12)
#' m <- qp_model(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
#'               lower = 0, upper = 0.6)
#' for (shift in c(0, 0.01, 0.02)) {
#'   qp_update(m, f = -(mu + shift * c(1, 0, -1)))
#'   print(qp_solve_model(m)$x)
#' }
#' m
qp_model <- function(
  H,
  f,
  A = NULL,
  bl = NULL,
  bu = NULL,
  lower = NULL,
  upper = NULL,
  binary = NULL,
  binary_rows = NULL,
  settings = qp_settings()
) {
  call <- sys.call()
  problem <- zqp_prepare(
    H,
    f,
    A,
    bl,
    bu,
    lower,
    upper,
    call,
    binary = binary,
    binary_rows = binary_rows
  )
  settings <- zqp_settings_arg(settings, call)
  zqp_call_model(problem, settings)
}

# The model from a prepared problem (zqp_prepare()): the external pointer C
# makes, which owns DAQP's workspace, and x's names. Nothing else is kept in
# R: copies of the list share the pointer, so whatever changes lives behind
# it.
zqp_call_model <- function(problem, settings) {
  ptr <- .Call(
    zqp_model_new,
    problem$H,
    problem$f,
    problem$A,
    problem$bl,
    problem$bu,
    problem$lower,
    problem$upper,
    problem[["binary"]],
    settings
  )
  structure(list(ptr = ptr, x_names = problem$names), class = "zuqp_model")
}

#' Update a model in place
#'
#' Changes part of the problem a [qp_model()] holds, keeping DAQP's
#' workspace and the working set of the last solve, so that the next
#' [qp_solve_model()] starts warm. Each argument given replaces that part of
#' the problem; `NULL`, the default, leaves it as it is (so a side is made
#' unbounded with `-Inf` or `Inf`, not `NULL`). DAQP updates only what
#' changed: an update of `f` or of the sides is cheap, and one of `H` or `A`
#' factorises the working set again.
#'
#' The model is changed in place, and every copy of it sees the change.
#'
#' @section Refusals:
#' The arguments are checked as [qp_solve()] checks them, and against the
#' model: `H` and `A` must keep their dimensions, the vectors their lengths,
#' every bound and row its equality status (equal sides or not), every
#' binary bound and row both its sides finite, and a model made with
#' `H = NULL` takes no `H`. A refusal is an error of class
#' `zuqp_invalid_argument`, raised before anything reaches the model, which
#' is left exactly as it was, whichever argument was at fault.
#'
#' @section Updates DAQP refuses:
#' DAQP checks an update as it forms it. An update it finds infeasible (a
#' zero row of `A` whose sides exclude 0, inconsistent equalities) is not an
#' error, as infeasibility is a status: the model holds the updated problem,
#' and [qp_solve_model()] reports `"infeasible"` for it. An update DAQP
#' refuses for another reason (a singular `H` with `eps_prox = 0`) raises an
#' error of class `zuqp_setup_error` naming DAQP's status, as [qp_solve()]
#' does for the same problem; the model still holds the updated problem, and
#' each solve reports that status. Either way DAQP forms the refused part
#' again at each solve, and the next update it accepts clears it (D19).
#' A model set up again this way, whose memory DAQP could not allocate,
#' raises `zuqp_alloc_error` from the update or solve that set it up; it
#' holds the problem, and the next update or solve tries again.
#'
#' @param m A model, from [qp_model()].
#' @param f The linear term, a vector of length `n`.
#' @param bl,bu The sides of the rows of `A`, vectors of length `nrow(A)` or
#'   1.
#' @param lower,upper Bounds on `x`, vectors of length `n` or 1.
#' @param H The quadratic term, an `n` by `n` symmetric matrix, for a model
#'   made with one.
#' @param A The constraint matrix, of the model's dimensions.
#'
#' @returns `m`, invisibly.
#' @seealso [qp_model()], [qp_solve_model()].
#' @export
#' @examples
#' m <- qp_model(diag(2), c(-1, -1), lower = 0, upper = 2)
#' qp_solve_model(m)$x
#' qp_update(m, f = c(-3, 1), upper = c(1, 2))
#' qp_solve_model(m)$x
qp_update <- function(
  m,
  f = NULL,
  bl = NULL,
  bu = NULL,
  lower = NULL,
  upper = NULL,
  H = NULL,
  A = NULL
) {
  call <- sys.call()
  ptr <- zqp_model_ptr(m, call)
  # The dimensions are the workspace's, read from C, whatever the list says.
  dims <- .Call(zqp_model_dims, ptr)
  n <- dims[[1]]
  r <- dims[[2]]
  # Everything is checked before anything is passed on: an error here, of
  # any kind, leaves the model as it was.
  if (!is.null(f)) {
    f <- zqp_update_f(f, n, call)
  }
  if (!is.null(lower)) {
    lower <- zqp_update_side(lower, n, "lower", -Inf, call)
  }
  if (!is.null(upper)) {
    upper <- zqp_update_side(upper, n, "upper", Inf, call)
  }
  if (!is.null(bl)) {
    bl <- zqp_update_side(bl, r, "bl", -Inf, call)
  }
  if (!is.null(bu)) {
    bu <- zqp_update_side(bu, r, "bu", Inf, call)
  }
  if (!is.null(H)) {
    if (dims[[3]] == 1L) {
      zqp_invalid(zqp_lp_h_message, call = call)
    }
    H <- zqp_update_matrix(H, n, n, "H", call)
    H <- unname(zqp_symmetric(H, call))
  }
  if (!is.null(A)) {
    A <- zqp_update_matrix(A, r, n, "A", call)
    dimnames(A) <- NULL
    if (r == 0) {
      A <- NULL
    }
  }
  if (
    !is.null(f) ||
      !is.null(lower) ||
      !is.null(upper) ||
      !is.null(bl) ||
      !is.null(bu) ||
      !is.null(H) ||
      !is.null(A)
  ) {
    .Call(zqp_model_update, ptr, f, bl, bu, lower, upper, H, A)
  }
  invisible(m)
}

zqp_lp_h_message <- paste(
  "`H` cannot be updated in a model made with `H = NULL` (a linear program):",
  "rebuild it with qp_model()."
)

zqp_dims_message <- "a model keeps its dimensions; rebuild it with qp_model() to change them."

zqp_update_f <- function(f, n, call) {
  f <- zqp_numeric_vector(f, "f", call)
  if (length(f) != n) {
    zqp_invalid(
      sprintf(
        "`f` must have length %s, as the model's; it has %s: %s",
        zqp_num(n),
        zqp_num(length(f)),
        zqp_dims_message
      ),
      call = call
    )
  }
  if (!all(is.finite(f))) {
    zqp_invalid(
      "`f` must be finite: it has NA, NaN or an infinite entry.",
      call = call
    )
  }
  unname(as.double(f))
}

# One side of an update: as qp_solve() takes it (zqp_side()), with the
# infinity that bounds nothing refused on the other side. Whether it crosses
# the other side, or changes an equality, is checked in C against the model's
# current sides, before the model is touched.
zqp_update_side <- function(v, len, name, unbounded, call) {
  v <- zqp_side(v, len, name, unbounded, call)
  zqp_side_direction(v, name, unbounded, call)
  v
}

# H or A in an update: a matrix as qp_solve() takes it, of the model's
# dimensions.
zqp_update_matrix <- function(x, rows, cols, name, call) {
  dims <- zqp_matrix_dim(x, name, call)
  if (dims[[1]] != rows || dims[[2]] != cols) {
    zqp_invalid(
      sprintf(
        "`%s` must be %s by %s, as the model's is; it is %s by %s: %s",
        name,
        zqp_num(rows),
        zqp_num(cols),
        zqp_num(dims[[1]]),
        zqp_num(dims[[2]]),
        zqp_dims_message
      ),
      call = call
    )
  }
  zqp_finite_matrix(x, name, call)
}

#' Solve the problem a model holds
#'
#' Solves the problem a [qp_model()] holds, as updated by [qp_update()],
#' starting from the working set the last solve left. The working set is
#' kept after every status, so a solve after `"infeasible"` or
#' `"iteration_limit"` starts from where that one stopped (D22), and solving
#' again after an iteration limit goes on towards the optimum.
#'
#' The result is the same as [qp_solve()] gives for the same problem, to
#' within DAQP's tolerances; only `iterations` differs, as the solve starts
#' warm.
#'
#' @param m A model, from [qp_model()].
#'
#' @returns A `zuqp_result`, as [qp_solve()] describes it. `setup_time` is 0,
#'   as DAQP set the model up in [qp_model()], unless this solve set it up
#'   itself, after a setup DAQP had found infeasible.
#' @seealso [qp_model()], [qp_update()].
#' @export
#' @examples
#' m <- qp_model(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = -Inf, bu = 1)
#' qp_solve_model(m)
qp_solve_model <- function(m) {
  zqp_call_solve_model(m, sys.call())
}

# The .Call, with the model's names put on x; `raw` adds the attribute
# "daqp", as zqp_call_solve() does, for the tests.
zqp_call_solve_model <- function(m, call = NULL, raw = FALSE) {
  ptr <- zqp_model_ptr(m, call)
  res <- .Call(zqp_model_solve, ptr, raw)
  if (!is.null(m$x_names)) {
    names(res$x) <- m$x_names
  }
  res
}

# The external pointer of a model, checked as far as R can: a zuqp_model
# whose `ptr` is an external pointer. C checks it again, and that it is a
# model's and not null, before it reads through it (D22).
zqp_model_ptr <- function(m, call) {
  if (!inherits(m, "zuqp_model")) {
    zqp_invalid("`m` must be a model, from qp_model().", call = call)
  }
  ptr <- if (is.list(m)) m[["ptr"]]
  if (typeof(ptr) != "externalptr") {
    zqp_invalid_model(
      "`m` is not a model made by qp_model(): it has no external pointer to a workspace.",
      call = call
    )
  }
  ptr
}

#' Print a model
#'
#' A `zuqp_model` prints what it holds without solving it: its dimensions,
#' whether it is a linear program, how many bounds and rows are equalities,
#' and how many times it has been solved, with the last status. A model
#' restored from a file prints as invalid.
#'
#' @param x A `zuqp_model`, from [qp_model()].
#' @param ... Ignored.
#'
#' @returns `format()`: a character vector, one element per line.
#'   `print()`: `x`, invisibly.
#' @export
#' @examples
#' m <- qp_model(diag(2), c(-1, -1), A = matrix(1, 1, 2), bl = 1, bu = 1)
#' m
#' qp_solve_model(m)
#' format(m)
format.zuqp_model <- function(x, ...) {
  ptr <- if (is.list(x)) x[["ptr"]]
  state <- if (typeof(ptr) == "externalptr") zqp_model_state_of(ptr)
  if (is.null(state)) {
    return(paste(
      "<zuqp_model> invalid: it has no workspace, as after readRDS() or",
      "load(); rebuild it with qp_model()"
    ))
  }
  count <- function(k, one, many) {
    sprintf("%d %s", k, if (k == 1) one else many)
  }
  solves <- sprintf("%d", state$solves)
  if (state$solves > 0) {
    last <- state$last_status
    if (identical(last, "unknown")) {
      last <- sprintf("unknown (DAQP exit flag %d)", state$last_code)
    }
    solves <- paste0(solves, ", the last ", last)
  }
  fields <- c(
    equalities = sprintf("%d", state$equalities),
    solves = solves
  )
  labels <- formatC(names(fields), width = -max(nchar(names(fields))))
  c(
    paste0(
      "<zuqp_model> ",
      if (state$lp) "linear program, ",
      count(state$n, "variable", "variables"),
      ", ",
      count(state$rows, "row of A", "rows of A")
    ),
    paste0("  ", labels, "  ", fields)
  )
}

#' @rdname format.zuqp_model
#' @export
print.zuqp_model <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

# What C knows of a model (zqp_model_state_call() in src/zqp_model.c), or
# NULL for a pointer that is not a live model's. A function of its own, so
# the tests can give format() a status DAQP does not return.
zqp_model_state_of <- function(ptr) {
  .Call(zqp_model_state, ptr)
}
