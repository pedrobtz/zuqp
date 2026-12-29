#' Solve a quadratic program
#'
#' Minimises `1/2 x' H x + f' x` subject to `lower <= x <= upper` and
#' `bl <= A x <= bu`, with DAQP's dual active-set method (design sections 5
#' and 6). A row or a bound with equal sides is an equality. `H` may be
#' singular, or `NULL` for a linear program, and some bounds and rows may be
#' binary: they take one of their two sides, by DAQP's branch and bound.
#'
#' A problem with no solution is an answer, not an error: `status` and
#' `success` say what happened. `qp_solve()` raises an error, of class
#' `zuqp_invalid_argument`, only for invalid input; of class
#' `zuqp_setup_error` when DAQP refuses to set the problem up for a reason
#' other than infeasibility; and of class `zuqp_alloc_error` when DAQP
#' could not allocate the memory the problem needs.
#'
#' @section Inputs:
#' `H` and `A` may be double or integer matrices, or any `Matrix` object
#' (such as the result of `Matrix::nearPD()`); their dimensions are checked
#' before they are converted. Logical matrices, data frames and a plain vector
#' for `A` are refused. `f` and the bounds are double or integer vectors;
#' bounds of length 1 are recycled. `NA` and `NaN` are refused everywhere:
#' an unbounded side is `-Inf` or `Inf`, and a finite side must be smaller
#' in size than DAQP's infinity, `1e30`. `H` must be symmetric to `1e-10`
#' relative to its largest entry, and is then symmetrised.
#'
#' `H = NULL` makes a linear program, which needs `f`; `f = NULL` with an `H`
#' is a zero linear term. `A = NULL` and an `A` with no rows both mean no
#' general constraints. Above 5,000 variables `qp_solve()` warns, with class
#' `zuqp_large_problem`: DAQP is dense, and `osqp` suits large sparse
#' problems better.
#'
#' @section Exactness:
#' DAQP forms `x` from its dual, so a bound in the final working set is met
#' only to rounding. zuqp sets `x` exactly to every such bound, a change
#' smaller than `primal_tol` that does not change the problem (D20); after a
#' branch and bound, which leaves no working set of its own, it sets each
#' binary bound within `primal_tol` of a side to that side. A singular `H` or
#' a linear program is solved by proximal-point iterations, whose stop test
#' is absolute, so a problem whose terms are small can be further from its
#' optimum than the tolerances suggest; `qp_settings(polish = TRUE)` solves
#' the final working set again with the original `H`.
#'
#' Small costs are where that test fails outright (D23). A linear program
#' whose costs are all below 1 in size is given to DAQP with `f` times the
#' power of two that puts `max(abs(f))` between 1 and 2, which changes no
#' bit of `x`; `duals` are divided by it, and `fval_bound` and `abs_subopt`
#' multiplied by it, so that every number reported or set is in the units
#' of the problem as given. And when the proximal iterations end with DAQP
#' calling the result optimal, without binary constraints, zuqp checks the
#' KKT conditions: the largest entry of
#' `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]`, over the largest term
#' it sums, must be at most `1e-4`. A result that fails is
#' `"optimal_inexact"`, with `x` and without success, and `code` stays
#' DAQP's 1. A semidefinite `H` with small costs in its null space is the
#' case scaling cannot reach.
#'
#' Costs that dwarf `H` are the opposite case (D23, zuqp#50). When
#' `max(abs(f))` is more than `1e7` times `max(abs(diag(H)))` times the
#' largest size of a bound (and 1), every variable has two finite bounds,
#' binaries included, and `eps_prox` is automatic, DAQP is given `eps_prox`
#' made positive: it then solves the problem by proximal-point iterations,
#' `regularised` is `TRUE`, and the check above applies. In a direction
#' where `H` is far flatter than `abs(eps_prox)`, `x` can be off while the
#' value is right.
#'
#' @section Binary constraints:
#' `binary` names variables and `binary_rows` names rows of `A`, by index or
#' as a logical vector, and each one named takes its lower or its upper side
#' and nothing between: `x[i]` is `lower[i]` or `upper[i]`, and `A[i, ] %*% x`
#' is `bl[i]` or `bu[i]`. A binary variable with neither bound given takes 0
#' or 1; otherwise both sides must be finite, for DAQP would relax an
#' infinite one. Together they name at most `n` bounds and rows, the most
#' DAQP's branch and bound takes. `H` may be singular, or `NULL` for a
#' mixed-integer linear program.
#'
#' A branch and bound reports no `duals` or `active`, since its final working
#' set is not the solution's; `nodes` counts the nodes it explored, and
#' `iter_limit` bounds each relaxation, not the tree. Only `time_limit` and
#' the pruning settings `abs_subopt` and `rel_subopt` stop it early: a limit
#' reached with an integer-feasible point is the status `"feasible"`, and a
#' solution within the pruning tolerances of the optimum is `"optimal"`.
#' `fval_bound` is checked on the point found, after the tree, and does not
#' prune it.
#'
#' With a singular `H` or a linear program, DAQP's branch and bound
#' regularises the problem with fixed weights and branches on that, so its
#' incumbent can be off the optimum, or break a bound or a row by more than
#' `primal_tol`. zuqp solves the incumbent's leaf again, every binary fixed
#' at its side, as a continuous problem, and reports that point. When the
#' leaf's optimum is better than the incumbent by more than `1e-8` of the
#' objective's terms (`sum(abs(f * x)) + sum(abs(H * outer(x, x))) / 2`),
#' or the leaf fails the check of "Exactness", the result is
#' `"optimal_inexact"` without success, and `code` stays DAQP's.
#'
#' The leaf's multipliers then bound every other leaf. When they cannot
#' rule out a better one, zuqp solves each leaf one binary away that they
#' leave open, and a better one is the point reported: a success with one
#' binary or when its own multipliers rule out every other leaf, and
#' `"optimal_inexact"` without success otherwise. A better leaf two or more
#' binaries away is not searched for.
#'
#' A binary variable whose row and column of `H` are zero is given the term
#' `delta / 2 * (x - lower) * (x - upper)`, with `delta` the largest
#' diagonal entry of `H`. It is 0 at both sides, so the problem is the
#' same; `value`, `fval_bound` and the pruning tolerances are in the
#' caller's terms.
#'
#' @param H The quadratic term, an `n` by `n` symmetric positive semidefinite
#'   matrix, or `NULL` for a linear program.
#' @param f The linear term, a vector of length `n`, or `NULL` for zero.
#' @param A The constraint matrix, with `n` columns and one row per
#'   constraint, or `NULL` for none.
#' @param bl,bu The lower and upper sides of the rows of `A`, vectors of
#'   length `nrow(A)` or 1; `NULL` is `-Inf` and `Inf`.
#' @param lower,upper Bounds on `x`, vectors of length `n` or 1; `NULL` is
#'   `-Inf` and `Inf`.
#' @param binary The binary variables: indices from 1 to `n`, a logical
#'   vector of length `n`, or `NULL` for none. See "Binary constraints".
#' @param binary_rows The binary rows of `A`: indices from 1 to `nrow(A)`, a
#'   logical vector of length `nrow(A)`, or `NULL` for none.
#' @param settings DAQP's settings, from [qp_settings()].
#'
#' @returns A list of class `zuqp_result`:
#'
#' * `x`: the solution, a double vector of length `n`, `NA` when there is
#'   none; named from `colnames(H)`, else `names(f)`.
#' * `value`: the objective at `x`, a double, `NA` with `x`.
#' * `status`: what happened, a string, never `NA`: `"optimal"`,
#'   `"infeasible"`, `"unbounded"`, `"iteration_limit"`, `"time_limit"`,
#'   `"cycling"`, `"optimal_inexact"`, `"nonconvex"`,
#'   `"overdetermined_initial"`, `"feasible"`, `"soft_optimal"`,
#'   `"constrained_point"`, `"unsupported"`, or `"unknown"` for an exit flag
#'   this version of zuqp does not know. `"optimal_inexact"` is DAQP's, or
#'   zuqp's when DAQP's optimum fails its KKT check (see "Exactness") or
#'   the checks of a branch and bound's incumbent (see "Binary
#'   constraints").
#' * `success`: `TRUE` for `"optimal"` and `"soft_optimal"`, and for
#'   `"optimal_inexact"` on a problem with binary constraints, where a
#'   singular `H` makes it routine, unless zuqp's checks gave that status;
#'   `FALSE` otherwise, `"feasible"` included; never `NA`.
#'   `status == "optimal"` is the strict test.
#' * `duals`: DAQP's multipliers, bounds first then the rows of `A`:
#'   negative when the lower side is active, positive when the upper side
#'   is, either sign for an equality, so that
#'   `H x + f + duals[1:n] + t(A) %*% duals[-(1:n)]` is zero. `NA` when
#'   `success` is `FALSE`, and after a branch and bound.
#' * `active`: a logical vector in the same order, `TRUE` for the
#'   constraints in DAQP's final working set. An equality the unconstrained
#'   solution already meets is active with a dual of 0. `NA` with `duals`.
#' * `regularised`: `TRUE` when DAQP used proximal-point iterations, as for
#'   a singular `H` or a linear program. It can be `FALSE` for a singular
#'   `H` whose binaries with no curvature, once given some, leave none
#'   singular (see "Binary constraints").
#' * `iterations`, `nodes`: DAQP's counts, integers; with binary
#'   constraints `nodes` counts the branch and bound's nodes and
#'   `iterations` those of every relaxation, and without them `nodes`
#'   counts proximal-point iterations.
#' * `solve_time`, `setup_time`: seconds, from DAQP's timer.
#' * `code`: DAQP's exit flag, an integer.
#' @export
#' @examples
#' # Three assets: weights that sum to one, each between 0 and 0.6.
#' Sigma <- matrix(c(0.040, 0.006, 0.004,
#'                   0.006, 0.090, 0.010,
#'                   0.004, 0.010, 0.160), nrow = 3)
#' mu <- c(0.05, 0.08, 0.12)
#' res <- qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
#'                 lower = 0, upper = 0.6)
#' res$x
#' res$status
#'
#' # No solution is a status, not an error.
#' qp_solve(Sigma, -mu, A = matrix(1, 1, 3), bl = 1, bu = 1,
#'          lower = 0, upper = 0.3)$status
#'
#' # A knapsack: take each item or not, at most 165 in weight, the most
#' # profit.
#' w <- c(23, 31, 29, 44, 53, 38, 63, 85, 89, 82)
#' profit <- c(92, 57, 49, 68, 60, 43, 67, 84, 87, 72)
#' res <- qp_solve(NULL, -profit, A = matrix(w, 1), bl = -Inf, bu = 165,
#'                 binary = 1:10)
#' res$x
#' -res$value
qp_solve <- function(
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
  zqp_call_solve(problem, settings)
}

# The .Call, with the names of x put on; `raw` adds the attribute "daqp",
# what DAQP itself left (src/zqp_result.c), for the tests.
zqp_call_solve <- function(problem, settings, raw = FALSE) {
  res <- .Call(
    zqp_solve,
    problem$H,
    problem$f,
    problem$A,
    problem$bl,
    problem$bu,
    problem$lower,
    problem$upper,
    problem[["binary"]],
    settings,
    raw
  )
  if (!is.null(problem$names)) {
    names(res$x) <- problem$names
  }
  res
}

# Settings as qp_solve() takes them: a zuqp_settings list, checked again, so
# a field changed after qp_settings() is refused or converted as there. The
# defaults need no check again (zuqp#33): identical() compares pointers
# first, so qp_settings() itself costs nothing here.
zqp_settings_arg <- function(settings, call) {
  if (identical(settings, zqp_settings_cache)) {
    return(zqp_settings_cache)
  }
  if (
    !inherits(settings, "zuqp_settings") ||
      !is.list(settings) ||
      !identical(names(settings), zqp_settings_names)
  ) {
    zqp_invalid("`settings` must come from qp_settings().", call = call)
  }
  zqp_check_settings(unclass(settings), call = call)
}

# Sizes DAQP computes in int (design section 11, zuqp#26): its LDL factor
# holds (n + 1)(n + 2) / 2 entries, formed as an int product, so n is at
# most 46339; A's r * n entries and the n + r constraints are int too.
zqp_max_n <- 46339L
zqp_large_n <- 5000L

# `a_desc` describes A's shape in the message, for a caller whose A is laid
# out another way (qp_solve_quadprog()'s Amat).
zqp_check_dims <- function(n, r, call, a_desc = NULL) {
  if (n > zqp_max_n) {
    zqp_invalid(
      sprintf(
        "zuqp solves at most %d variables, which DAQP's int sizes allow; this problem has %s.",
        zqp_max_n,
        zqp_num(n)
      ),
      call = call
    )
  }
  if (as.double(n) * r > .Machine$integer.max || n + r > .Machine$integer.max) {
    if (is.null(a_desc)) {
      a_desc <- sprintf("`A` has %s rows of %s columns", zqp_num(r), zqp_num(n))
    }
    zqp_invalid(
      sprintf(
        "%s, past what DAQP's int indices hold (.Machine$integer.max entries and constraints).",
        a_desc
      ),
      call = call
    )
  }
  invisible()
}

# The names messages give the arguments of zqp_prepare(): qp_solve()'s own,
# or, for qp_solve_quadprog(), the solve.QP() argument each comes from.
zqp_labels <- c(
  H = "H",
  f = "f",
  A = "A",
  bl = "bl",
  bu = "bu",
  lower = "lower",
  upper = "upper"
)

# Every argument of qp_solve() but the settings, checked (design sections
# 6, 8 and 10, D22) and in the form src/zqp_pack.c reads: double vectors and
# matrices, bounds at full length, a symmetric H, and A NULL without rows.
# Without binaries the fast path is tried first (zuqp#33, design section
# 15); what it declines, the checked path checks, converts or refuses.
zqp_prepare <- function(
  H,
  f,
  A,
  bl,
  bu,
  lower,
  upper,
  call = NULL,
  labels = zqp_labels,
  binary = NULL,
  binary_rows = NULL
) {
  if (is.null(binary) && is.null(binary_rows)) {
    fast <- zqp_prepare_fast(H, f, A, bl, bu, lower, upper)
    if (!is.null(fast)) {
      return(fast)
    }
  }
  zqp_prepare_checked(
    H,
    f,
    A,
    bl,
    bu,
    lower,
    upper,
    call,
    labels,
    binary,
    binary_rows
  )
}

# zqp_prepare()'s common case, without binaries (zuqp#33): double matrices
# and vectors with no class, of the right shapes, whose values
# zqp_prepare_checked() would accept and leave as they are. It returns the
# list zqp_prepare_checked() would return, or NULL for anything else, valid
# or not. It never signals a condition, so the checked path stays the only
# source of errors, warnings and conversions. test-prepare.R compares the
# two paths.
zqp_prepare_fast <- function(H, f, A, bl, bu, lower, upper) {
  if (!is.null(f) && (!is.double(f) || is.object(f) || !is.null(dim(f)))) {
    return(NULL)
  }
  nm <- NULL
  if (is.null(H)) {
    if (is.null(f)) {
      return(NULL)
    }
    n <- length(f)
  } else {
    if (!is.double(H) || !is.matrix(H) || is.object(H)) {
      return(NULL)
    }
    d <- dim(H)
    n <- d[[1L]]
    if (d[[2L]] != n) {
      return(NULL)
    }
    nm <- dimnames(H)[[2L]]
    H <- unname(H)
  }
  # The checked path warns above zqp_large_n.
  if (n < 1L || n > zqp_large_n) {
    return(NULL)
  }
  if (!is.null(f)) {
    if (length(f) != n) {
      return(NULL)
    }
    if (is.null(nm)) {
      nm <- names(f)
    }
    f <- as.double(f)
  }
  r <- 0L
  if (!is.null(A)) {
    if (!is.double(A) || !is.matrix(A) || is.object(A)) {
      return(NULL)
    }
    d <- dim(A)
    r <- d[[1L]]
    if (
      d[[2L]] != n ||
        as.double(n) * r > .Machine$integer.max ||
        n + as.double(r) > .Machine$integer.max
    ) {
      return(NULL)
    }
    if (r > 0L) {
      dimnames(A) <- NULL
    } else {
      A <- NULL
    }
  }
  lower <- zqp_side_fast(lower, n, -Inf)
  upper <- zqp_side_fast(upper, n, Inf)
  bl <- zqp_side_fast(bl, r, -Inf)
  bu <- zqp_side_fast(bu, r, Inf)
  if (is.null(lower) || is.null(upper) || is.null(bl) || is.null(bu)) {
    return(NULL)
  }
  # Finite H, f and A, H symmetric to the bit, and the sides within DAQP's
  # range and ordered, in C (src/zqp_pack.c).
  if (!.Call(zqp_fast_values, H, f, A, lower, upper, bl, bu)) {
    return(NULL)
  }
  list(
    H = H,
    f = f,
    A = A,
    bl = bl,
    bu = bu,
    lower = lower,
    upper = upper,
    names = nm,
    binary = NULL
  )
}

# One side for zqp_prepare_fast(): NULL as unbounded, or a double vector
# with no class and no dim, of length `len` or of length 1 recycled; NULL
# for anything else.
zqp_side_fast <- function(v, len, unbounded) {
  if (is.null(v)) {
    return(rep(unbounded, len))
  }
  if (!is.double(v) || is.object(v) || !is.null(dim(v))) {
    return(NULL)
  }
  k <- length(v)
  if (k == len) {
    return(as.double(v))
  }
  if (k == 1L && len > 0L) {
    return(rep(as.double(v), len))
  }
  NULL
}

# zqp_prepare() with every check: the only source of its errors, warnings
# and conversions.
zqp_prepare_checked <- function(
  H,
  f,
  A,
  bl,
  bu,
  lower,
  upper,
  call = NULL,
  labels = zqp_labels,
  binary = NULL,
  binary_rows = NULL
) {
  if (is.null(H)) {
    if (is.null(f)) {
      zqp_invalid(
        "`H` and `f` cannot both be NULL: a linear program (`H = NULL`) needs `f`.",
        call = call
      )
    }
    f <- zqp_numeric_vector(f, labels[["f"]], call)
    n <- length(f)
  } else {
    dims <- zqp_matrix_dim(H, labels[["H"]], call)
    if (dims[[1]] != dims[[2]]) {
      zqp_invalid(
        sprintf(
          "`%s` must be square; it is %s by %s.",
          labels[["H"]],
          zqp_num(dims[[1]]),
          zqp_num(dims[[2]])
        ),
        call = call
      )
    }
    n <- dims[[1]]
  }
  if (n < 1) {
    zqp_invalid("The problem must have at least one variable.", call = call)
  }

  r <- 0
  if (!is.null(A)) {
    dims <- zqp_matrix_dim(A, labels[["A"]], call)
    if (dims[[2]] != n) {
      zqp_invalid(
        sprintf(
          "`%s` must have %s columns, one per variable; it has %s.",
          labels[["A"]],
          zqp_num(n),
          zqp_num(dims[[2]])
        ),
        call = call
      )
    }
    r <- dims[[1]]
  }
  # Before as.matrix(), so a sparse A too large for DAQP is never made
  # dense.
  zqp_check_dims(n, r, call)
  # Also before as.matrix(), which for a large sparse H is where the time and
  # memory go.
  if (n > zqp_large_n) {
    zqp_warn(
      "zuqp_large_problem",
      sprintf(
        "This problem has %s variables: DAQP is dense, so `osqp` may suit it better.",
        zqp_num(n)
      ),
      call = call
    )
  }

  nm <- NULL
  if (!is.null(H)) {
    nm <- colnames(H)
    H <- zqp_finite_matrix(H, labels[["H"]], call)
    H <- zqp_symmetric(H, call, labels[["H"]])
  }
  if (!is.null(f)) {
    f <- zqp_numeric_vector(f, labels[["f"]], call)
    if (length(f) != n) {
      zqp_invalid(
        sprintf(
          "`%s` must have length %s, one per variable; it has %s.",
          labels[["f"]],
          zqp_num(n),
          zqp_num(length(f))
        ),
        call = call
      )
    }
    if (!all(is.finite(f))) {
      zqp_invalid(
        sprintf(
          "`%s` must be finite: it has NA, NaN or an infinite entry.",
          labels[["f"]]
        ),
        call = call
      )
    }
    if (is.null(nm)) {
      nm <- names(f)
    }
    f <- as.double(f)
  }

  if (r > 0) {
    A <- zqp_finite_matrix(A, labels[["A"]], call)
    dimnames(A) <- NULL
  } else {
    A <- NULL
  }

  sides <- zqp_sides(
    lower,
    upper,
    n,
    labels[["lower"]],
    labels[["upper"]],
    call
  )
  rows <- zqp_sides(bl, bu, r, labels[["bl"]], labels[["bu"]], call)
  bin <- zqp_binaries(binary, binary_rows, sides, rows, n, r, call)

  list(
    H = if (is.null(H)) NULL else unname(H),
    f = if (is.null(f)) NULL else unname(f),
    A = A,
    bl = rows$lower,
    bu = rows$upper,
    lower = bin$lower,
    upper = bin$upper,
    names = nm,
    binary = bin$binary
  )
}

# The binary constraints (D17, design sections 6 and 10): `binary`, variables
# whose value is one of their two bounds, and `binary_rows`, rows of A whose
# value is one of their two sides. Each is NULL, indices, or a logical vector
# of full length. A binary variable with both bounds infinite takes 0 or 1;
# otherwise both sides of every binary bound and row must be finite, as DAQP
# relaxes an infinite one and reports the relaxation as optimal. At most n
# binaries in all, as DAQP's setup refuses more (-6). Returns the bounds,
# with the {0, 1} default in them, and `binary`, a logical vector over the
# bounds then the rows, or NULL when there are none.
zqp_binaries <- function(binary, binary_rows, sides, rows, n, r, call) {
  vars <- zqp_binary_set(binary, n, "binary", "variables", call)
  bin_rows <- zqp_binary_set(binary_rows, r, "binary_rows", "rows of `A`", call)
  count <- sum(vars) + sum(bin_rows)
  if (count > n) {
    zqp_invalid(
      sprintf(
        "At most %s binary bounds and rows together, one per variable, which DAQP's branch and bound takes; this problem has %s.",
        zqp_num(n),
        zqp_num(count)
      ),
      call = call
    )
  }
  lower <- sides$lower
  upper <- sides$upper
  zero_one <- vars & is.infinite(lower) & is.infinite(upper)
  lower[zero_one] <- 0
  upper[zero_one] <- 1
  half <- which(vars & (is.infinite(lower) | is.infinite(upper)))
  if (length(half) > 0) {
    zqp_invalid(
      sprintf(
        "Binary variable %d has an infinite bound: it takes its lower or its upper bound, so both must be finite (or both infinite, for 0 and 1).",
        half[[1]]
      ),
      call = call
    )
  }
  half <- which(bin_rows & (is.infinite(rows$lower) | is.infinite(rows$upper)))
  if (length(half) > 0) {
    zqp_invalid(
      sprintf(
        "Binary row %d of `A` has an infinite side: it takes `bl` or `bu`, so both must be finite.",
        half[[1]]
      ),
      call = call
    )
  }
  list(
    lower = lower,
    upper = upper,
    binary = if (count > 0) c(vars, bin_rows)
  )
}

# One of binary and binary_rows as a logical vector of length `len`: NULL is
# none; a logical vector must have length `len` and no NA; indices are whole
# numbers from 1 to `len`, each at most once.
zqp_binary_set <- function(v, len, name, what, call) {
  if (is.null(v)) {
    return(rep(FALSE, len))
  }
  if (is.object(v) || !(is.logical(v) || is.numeric(v)) || length(dim(v)) > 1) {
    zqp_invalid(
      sprintf(
        "`%s` must be indices of %s or a logical vector, not %s.",
        name,
        what,
        class(v)[[1]]
      ),
      call = call
    )
  }
  if (is.logical(v)) {
    if (length(v) != len || anyNA(v)) {
      zqp_invalid(
        sprintf(
          "`%s` as a logical vector must have length %s, one per %s, and no NA; it has length %s.",
          name,
          zqp_num(len),
          if (name == "binary") "variable" else "row of `A`",
          zqp_num(length(v))
        ),
        call = call
      )
    }
    return(as.vector(v))
  }
  if (length(v) > 0 && len == 0) {
    zqp_invalid(
      sprintf("`%s` is given, but `A` has no rows for it to name.", name),
      call = call
    )
  }
  v <- as.double(v)
  bad <- is.na(v) | !is.finite(v) | v != trunc(v) | v < 1 | v > len
  if (any(bad)) {
    zqp_invalid(
      sprintf(
        "`%s` must be whole numbers from 1 to %s, indices of %s; it has %s.",
        name,
        zqp_num(len),
        what,
        zqp_num(v[bad][[1]])
      ),
      call = call
    )
  }
  if (anyDuplicated(v)) {
    zqp_invalid(
      sprintf(
        "`%s` names %s more than once.",
        name,
        zqp_num(v[anyDuplicated(v)])
      ),
      call = call
    )
  }
  out <- rep(FALSE, len)
  out[v] <- TRUE
  out
}

# The dimensions of a matrix argument, before it is converted (D22): a base
# matrix or a Matrix object; not a data frame, a vector or any other class.
zqp_matrix_dim <- function(x, name, call) {
  if (is.data.frame(x)) {
    zqp_invalid(
      sprintf("`%s` must be a matrix, not a data frame.", name),
      call = call
    )
  }
  ok <- inherits(x, "Matrix") || (is.matrix(x) && !is.object(x))
  if (!ok) {
    zqp_invalid(
      sprintf("`%s` must be a numeric matrix or a Matrix object.", name),
      call = call
    )
  }
  d <- dim(x)
  if (length(d) != 2) {
    zqp_invalid(sprintf("`%s` must have two dimensions.", name), call = call)
  }
  as.double(d)
}

# A matrix argument as a double matrix with finite entries: double or
# integer only, so logical and pattern matrices, base or Matrix, are
# refused.
zqp_finite_matrix <- function(x, name, call) {
  x <- as.matrix(x)
  if (!(typeof(x) %in% c("double", "integer"))) {
    zqp_invalid(
      sprintf(
        "`%s` must be numeric (double or integer), not %s.",
        name,
        typeof(x)
      ),
      call = call
    )
  }
  storage.mode(x) <- "double"
  if (!all(is.finite(x))) {
    zqp_invalid(
      sprintf(
        "`%s` must be finite: it has NA, NaN or an infinite entry.",
        name
      ),
      call = call
    )
  }
  x
}

# Symmetric to 1e-10 relative to its largest entry, then symmetrised
# (design section 8). (H + t(H)) / 2 is symmetric to the bit, which
# src/zqp_pack.c relies on; an exactly symmetric H is left as it is.
zqp_symmetric <- function(H, call, name = "H") {
  diff <- max(abs(H - t(H)))
  if (diff == 0) {
    return(H)
  }
  scale <- max(abs(H))
  if (diff > 1e-10 * scale) {
    zqp_invalid(
      sprintf(
        "`%s` must be symmetric: it differs from its transpose by %s, past 1e-10 times its largest entry (%s).",
        name,
        zqp_num(diff),
        zqp_num(scale)
      ),
      call = call
    )
  }
  H <- (H + t(H)) / 2
  if (!all(is.finite(H))) {
    zqp_invalid(
      sprintf(
        "`%s` has entries too large to symmetrise in double precision.",
        name
      ),
      call = call
    )
  }
  H
}

# A numeric vector argument: double or integer, with no class (a factor, a
# date or an integer64 would arrive as its codes). A one-dimensional array,
# and a matrix with one row or one column such as `A %*% x` gives, are taken
# as the vector of their entries; names(v) is kept, which a matrix has none
# of.
zqp_numeric_vector <- function(v, name, call) {
  d <- dim(v)
  shaped <- length(d) <= 1 || (length(d) == 2 && min(d) == 1)
  if (!is.numeric(v) || is.object(v) || !shaped) {
    zqp_invalid(
      sprintf(
        "`%s` must be a numeric vector (double or integer), or a matrix with one row or column.",
        name
      ),
      call = call
    )
  }
  if (!is.null(d)) {
    nm <- names(v)
    v <- as.vector(v)
    names(v) <- nm
  }
  v
}

# A pair of sides, `lo` and `up`, for `len` constraints: NULL is unbounded,
# length 1 is recycled; NA and NaN refused (use -Inf or Inf), +Inf as a lower
# side and -Inf as an upper one refused, a finite side at or past DAQP's
# 1e30 refused, and lo above up refused (design sections 6 and 10).
zqp_sides <- function(lo, up, len, lo_name, up_name, call) {
  lo <- zqp_side(lo, len, lo_name, -Inf, call)
  up <- zqp_side(up, len, up_name, Inf, call)
  zqp_side_direction(lo, lo_name, -Inf, call)
  zqp_side_direction(up, up_name, Inf, call)
  crossed <- which(lo > up)
  if (length(crossed) > 0) {
    i <- crossed[[1]]
    zqp_invalid(
      sprintf(
        "`%s` must not exceed `%s`: at %d, %s > %s.",
        lo_name,
        up_name,
        i,
        zqp_num(lo[[i]]),
        zqp_num(up[[i]])
      ),
      call = call
    )
  }
  list(lower = lo, upper = up)
}

# A lower side (`unbounded` -Inf) of Inf, or an upper side of -Inf, bounds
# nothing that any point meets.
zqp_side_direction <- function(v, name, unbounded, call) {
  if (unbounded < 0 && any(v == Inf)) {
    zqp_invalid(
      sprintf("`%s` cannot be Inf: no point is above it.", name),
      call = call
    )
  }
  if (unbounded > 0 && any(v == -Inf)) {
    zqp_invalid(
      sprintf("`%s` cannot be -Inf: no point is below it.", name),
      call = call
    )
  }
  invisible()
}

zqp_side <- function(v, len, name, unbounded, call) {
  if (is.null(v)) {
    return(rep(unbounded, len))
  }
  v <- zqp_numeric_vector(v, name, call)
  if (len == 0 && length(v) > 0) {
    zqp_invalid(
      sprintf("`%s` is given, but `A` has no rows for it to bound.", name),
      call = call
    )
  }
  if (length(v) == 1 && len > 0) {
    v <- rep(v, len)
  } else if (length(v) != len) {
    zqp_invalid(
      sprintf(
        "`%s` must have length %s or 1; it has %s.",
        name,
        zqp_num(len),
        zqp_num(length(v))
      ),
      call = call
    )
  }
  v <- as.double(v)
  if (anyNA(v)) {
    zqp_invalid(
      sprintf(
        "`%s` has NA or NaN: use -Inf or Inf for an unbounded side.",
        name
      ),
      call = call
    )
  }
  big <- which(is.finite(v) & abs(v) >= zqp_daqp_inf)
  if (length(big) > 0) {
    zqp_invalid(
      sprintf(
        "`%s` has %s at %d: a finite side must be smaller in size than DAQP's infinity, 1e30; use -Inf or Inf.",
        name,
        zqp_num(v[[big[[1]]]]),
        big[[1]]
      ),
      call = call
    )
  }
  as.vector(v)
}
