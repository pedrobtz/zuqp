#' Solve a quadratic program from quadprog's interface
#'
#' Takes the arguments of [quadprog::solve.QP()] and returns its list, so
#' that code written for quadprog moves over with a rename. It minimises
#' `1/2 x' Dmat x - dvec' x` subject to `t(Amat) %*% x >= bvec`, the first
#' `meq` columns of `Amat` as equalities, and solves it with DAQP, as
#' [qp_solve()] does, at the default [qp_settings()].
#'
#' @section Differences from quadprog:
#' The result has quadprog's fields, names, types and lengths. Where DAQP
#' and quadprog work differently, the values differ as follows (design
#' section 5):
#'
#' * `iterations` is DAQP's count followed by `NA`: DAQP does not count the
#'   constraints it drops, quadprog's second number.
#' * `iact` lists the active columns in ascending order, not in the order
#'   quadprog added them. It is `0` when no column is active, and `NA`
#'   when `Amat` has no columns, as in quadprog.
#' * `Lagrangian` is the size of each multiplier. quadprog's sign for an
#'   equality's multiplier is either; zuqp's is never negative.
#'
#' And some inputs are taken or refused where quadprog does otherwise:
#'
#' * `Dmat` must be symmetric to `1e-10` relative to its largest entry, as
#'   `H` must in [qp_solve()]; quadprog reads only its upper triangle.
#'   With `factorized = TRUE` both read only the upper triangle.
#' * A logical matrix and a `meq` that is not a whole number are refused;
#'   quadprog converts them.
#' * A `bvec` entry of `-Inf` is a column that bounds nothing; quadprog
#'   refuses it. `NA`, `NaN` and `Inf` are refused by both.
#' * A positive semidefinite `Dmat` is solved, as [qp_solve()] solves it,
#'   with `unconstrained.solution` `NA`, since there is no unique one;
#'   quadprog refuses any `Dmat` that is not positive definite. An
#'   indefinite `Dmat` is an error of class `zuqp_setup_error`.
#' * `factorized` must be `TRUE` or `FALSE`; quadprog converts it with
#'   `as.integer()`.
#' * With `factorized = TRUE`, zuqp forms `D` from `Dmat` and solves it
#'   with DAQP, so the accuracy is DAQP's on `D`, not quadprog's on its
#'   factor: an ill-conditioned `D` loses what forming it loses.
#'
#' @section Errors:
#' Where quadprog stops because the constraints are inconsistent,
#' `qp_solve_quadprog()` raises an error of class `zuqp_infeasible`.
#' Invalid input is an error of class `zuqp_invalid_argument`. When DAQP
#' ends with any other status that is not a solution (`"unbounded"`, for a
#' semidefinite `Dmat`, or an iteration limit), the error is of class
#' `zuqp_error` and its message names the status. All inherit `zuqp_error`.
#'
#' @param Dmat The matrix of the quadratic term, `n` by `n`, symmetric and
#'   positive definite (or semidefinite); a numeric matrix or any `Matrix`
#'   object, such as the result of `Matrix::nearPD()`. With
#'   `factorized = TRUE`, `R^-1` instead (see `factorized`).
#' @param dvec The vector of the linear term, of length `n`; note the sign:
#'   the objective has `- dvec' x`.
#' @param Amat The constraint matrix, `n` by `q`, one column per constraint.
#' @param bvec The constraints' right-hand sides, of length `q`; zeros when
#'   left out.
#' @param meq The number of equalities, the first `meq` columns of `Amat`:
#'   a whole number from 0 to `q`.
#' @param factorized `FALSE`, or `TRUE` when `Dmat` holds `J = R^-1`,
#'   where `D = R'R` is the matrix of the quadratic term (`R` its Cholesky
#'   factor), as in [quadprog::solve.QP()]. Only `J`'s upper triangle and
#'   diagonal are read, as quadprog reads them, so a `J` that is not
#'   triangular is taken as its upper triangle. Its diagonal must be
#'   nonzero, of either sign, and all its entries finite. zuqp forms `D`
#'   as `crossprod(backsolve(J, diag(n)))` and solves that.
#'
#' @returns A list, as [quadprog::solve.QP()] returns:
#'
#' * `solution`: the solution, a double vector of length `n`, unnamed.
#' * `value`: the objective at `solution`.
#' * `unconstrained.solution`: `solve(Dmat, dvec)`, or `NA` when `Dmat` is
#'   not positive definite: when the smallest pivot of `chol(Dmat)`,
#'   squared, is at most `1e-12` of `Dmat`'s largest diagonal entry, so a
#'   `Dmat` singular to rounding is `NA` too; with `factorized = TRUE`,
#'   `J %*% crossprod(J, dvec)`, as quadprog forms it.
#' * `iterations`: an integer vector, DAQP's iterations and `NA`.
#' * `Lagrangian`: the multipliers of the `q` constraints, never negative.
#' * `iact`: the active constraints, in ascending order; `0` when none is.
#' @seealso [qp_solve()], whose result has the status, the signed duals and
#'   DAQP's working set.
#' @export
#' @examples
#' # ?quadprog::solve.QP's example.
#' Dmat <- diag(3)
#' dvec <- c(0, 5, 0)
#' Amat <- matrix(c(-4, -3, 0, 2, 1, 0, 0, -2, 1), 3, 3)
#' bvec <- c(-8, 2, 0)
#' qp_solve_quadprog(Dmat, dvec, Amat, bvec = bvec)
#'
#' # Inconsistent constraints are an error, as in quadprog.
#' try(qp_solve_quadprog(diag(1), 1, cbind(1, -1), c(1, 0)))
qp_solve_quadprog <- function(
  Dmat,
  dvec,
  Amat,
  bvec,
  meq = 0,
  factorized = FALSE
) {
  call <- sys.call()
  # solve.QP() takes as.integer(factorized); zuqp refuses all but a flag.
  if (!isTRUE(factorized) && !isFALSE(factorized)) {
    zqp_invalid("`factorized` must be TRUE or FALSE.", call = call)
  }
  dims <- zqp_matrix_dim(Dmat, "Dmat", call)
  if (dims[[1]] != dims[[2]]) {
    zqp_invalid(
      sprintf(
        "`Dmat` must be square; it is %s by %s.",
        zqp_num(dims[[1]]),
        zqp_num(dims[[2]])
      ),
      call = call
    )
  }
  n <- dims[[1]]
  dvec <- zqp_numeric_vector(dvec, "dvec", call)
  if (length(dvec) != n) {
    zqp_invalid(
      sprintf(
        "`dvec` must have length %s, one per row of `Dmat`; it has %s.",
        zqp_num(n),
        zqp_num(length(dvec))
      ),
      call = call
    )
  }
  if (missing(Amat)) {
    zqp_invalid(
      "`Amat` is missing: give a matrix with no columns for no constraints, as solve.QP() needs.",
      call = call
    )
  }
  adims <- zqp_matrix_dim(Amat, "Amat", call)
  if (adims[[1]] != n) {
    zqp_invalid(
      sprintf(
        "`Amat` must have %s rows, one per variable; it has %s.",
        zqp_num(n),
        zqp_num(adims[[1]])
      ),
      call = call
    )
  }
  q <- adims[[2]]
  # Before t(Amat), so an Amat too large for DAQP is never copied or made
  # dense.
  zqp_check_dims(
    n,
    q,
    call,
    a_desc = sprintf("`Amat` is %s by %s", zqp_num(n), zqp_num(q))
  )
  if (missing(bvec) || is.null(bvec)) {
    bvec <- rep(0, q)
  }
  bvec <- zqp_numeric_vector(bvec, "bvec", call)
  if (length(bvec) != q) {
    zqp_invalid(
      sprintf(
        "`bvec` must have length %s, one per column of `Amat`; it has %s.",
        zqp_num(q),
        zqp_num(length(bvec))
      ),
      call = call
    )
  }
  meq <- zqp_meq(meq, q, call)
  if (factorized) {
    # After zqp_check_dims(), as an Amat too large is refused first.
    J <- zqp_factor(Dmat, call)
    Dmat <- crossprod(backsolve(J, diag(n)))
    J[lower.tri(J)] <- 0
  }

  # quadprog's problem in qp_solve()'s terms: f = -dvec, A = t(Amat), and
  # bvec the lower side of every row, the upper side of the first meq.
  bvec <- as.double(bvec)
  A <- NULL
  if (q > 0) {
    # A Matrix as a base matrix first: zuqp does not import Matrix, so t()
    # here would not reach its methods.
    if (inherits(Amat, "Matrix")) {
      Amat <- as.matrix(Amat)
    }
    A <- t(Amat)
  }
  problem <- zqp_prepare(
    Dmat,
    -as.double(dvec),
    A,
    bvec,
    c(bvec[seq_len(meq)], rep(Inf, q - meq)),
    NULL,
    NULL,
    call,
    labels = c(
      H = "Dmat",
      f = "dvec",
      A = "Amat",
      bl = "bvec",
      bu = "bvec",
      lower = "lower",
      upper = "upper"
    )
  )
  res <- zqp_call_solve(problem, zqp_settings_arg(qp_settings(), call))

  if (identical(res$status, "infeasible")) {
    zqp_infeasible(
      "The constraints are inconsistent: no point meets them all.",
      call = call
    )
  }
  if (!isTRUE(res$success)) {
    zqp_abort(
      character(),
      sprintf(
        "DAQP did not solve the problem: its status is %s (DAQP exit flag %d). qp_solve() returns the status instead.",
        res$status,
        res$code
      ),
      call = call
    )
  }

  rows <- n + seq_len(q)
  iact <- which(res$active[rows])
  if (length(iact) == 0) {
    # quadprog's iact[1:0]: its first entry, 0, or NA when q is 0.
    iact <- if (q > 0) 0L else NA_integer_
  }
  list(
    # Unnamed, as quadprog's (D22): zqp_call_solve() names x from Dmat.
    solution = unname(res$x),
    value = res$value,
    unconstrained.solution = if (factorized) {
      # quadprog's own formula, J J' d = D^-1 d.
      as.vector(J %*% crossprod(J, as.double(dvec)))
    } else {
      zqp_unconstrained(problem$H, as.double(dvec))
    },
    iterations = c(res$iterations, NA_integer_),
    Lagrangian = abs(res$duals[rows]),
    iact = iact
  )
}

# meq: a single whole number from 0 to q. quadprog truncates a fraction and
# takes TRUE as 1; zuqp refuses both (design section 5).
zqp_meq <- function(meq, q, call) {
  ok <- is.numeric(meq) &&
    !is.object(meq) &&
    length(meq) == 1 &&
    !is.na(meq) &&
    meq == round(meq) &&
    meq >= 0 &&
    meq <= q
  if (!ok) {
    given <- if (is.numeric(meq) && length(meq) == 1) {
      sprintf("; it is %s", zqp_num(meq))
    } else {
      ""
    }
    zqp_invalid(
      sprintf(
        "`meq` must be a whole number from 0 to %s, the columns of `Amat`%s.",
        zqp_num(q),
        given
      ),
      call = call
    )
  }
  as.integer(meq)
}

# Dmat under factorized = TRUE: J = R^-1, where D = R'R, as a double
# matrix. Only its upper triangle and diagonal are read, as in quadprog, so
# it need not be symmetric; every entry must be finite, as quadprog's
# .Fortran() call requires, and the diagonal nonzero, so that J is
# invertible. The diagonal's signs are free: J S factors the same D.
zqp_factor <- function(Dmat, call) {
  J <- zqp_finite_matrix(Dmat, "Dmat", call)
  dimnames(J) <- NULL
  zero <- which(diag(J) == 0)
  if (length(zero) > 0) {
    zqp_invalid(
      sprintf(
        "With `factorized = TRUE`, `Dmat` holds R^-1 (D = R'R) and its diagonal must be nonzero; entry %d is 0.",
        zero[[1]]
      ),
      call = call
    )
  }
  J
}

# solve(D, d) through D's Cholesky factor, as quadprog forms its
# unconstrained solution; NA when D is not positive definite, as a
# semidefinite D has no unique one. chol() factors a D singular to rounding
# with a pivot of rounding, and the solution is then huge (zuqp#64): D is
# taken as positive definite only when the smallest pivot, squared, is above
# 1e-12 of D's largest diagonal entry. Only chol()'s own refusal, "the
# leading minor of order k is not positive" in the session's language, is
# NA; any other error is raised.
zqp_unconstrained <- function(D, d) {
  R <- tryCatch(chol(D), error = function(e) {
    fmt <- gettext(
      "the leading minor of order %d is not positive",
      domain = "R"
    )
    if (!conditionMessage(e) %in% sprintf(fmt, seq_len(nrow(D)))) {
      stop(e)
    }
    NULL
  })
  if (is.null(R) || min(abs(diag(R)))^2 <= 1e-12 * max(abs(diag(D)))) {
    return(rep(NA_real_, length(d)))
  }
  backsolve(R, backsolve(R, d, transpose = TRUE))
}
