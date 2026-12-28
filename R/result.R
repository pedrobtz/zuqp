#' Print a result of qp_solve()
#'
#' A `zuqp_result` prints as a summary: the status, then the solution, its
#' objective, how many constraints are in DAQP's final working set, the
#' iterations, and whether DAQP regularised the problem. The status names
#' DAQP's exit flag when it is `"unknown"`, and when it is
#' `"optimal_inexact"` because DAQP's optimum failed one of zuqp's checks:
#' the KKT check, or after a branch and bound the re-solve of its incumbent
#' (see [qp_solve()]). The times are left
#' out, so that what prints does not change between runs. Numbers are
#' formatted with [format()], so R's `digits` and `OutDec` options apply.
#' The result itself is the list [qp_solve()] describes.
#'
#' @param x A `zuqp_result`, from [qp_solve()].
#' @param digits The significant digits for numbers.
#' @param ... For `print()`, passed on to `format()`, so that
#'   `print(x, digits = 3)` shows three digits; any other argument is
#'   ignored.
#'
#' @returns `format()`: a character vector, one element per line.
#'   `print()`: `x`, invisibly.
#' @export
#' @examples
#' res <- qp_solve(diag(2), c(-1, -1), lower = 0, upper = 0.5)
#' res
#' format(res)
format.zuqp_result <- function(
  x,
  digits = max(3L, getOption("digits") - 3L),
  ...
) {
  status <- x$status
  if (identical(status, "unknown")) {
    status <- sprintf("unknown (DAQP exit flag %d)", x$code)
  }
  # DAQP called it optimal, and zuqp's KKT check (D23) or its re-solve of
  # a branch and bound's incumbent (D18 as amended) did not.
  if (identical(status, "optimal_inexact") && identical(x$code, 1L)) {
    status <- "optimal_inexact (DAQP exit flag 1, failed zuqp's check)"
  }
  m <- length(x$active)
  fields <- c(
    x = zqp_format_numbers(x$x, digits),
    value = zqp_format_numbers(x$value, digits),
    active = if (anyNA(x$active)) {
      "NA"
    } else {
      sprintf(
        "%d of %d %s",
        sum(x$active),
        m,
        if (m == 1) "constraint" else "constraints"
      )
    },
    iterations = sprintf("%d", x$iterations),
    regularised = if (isTRUE(x$regularised)) "yes"
  )
  labels <- formatC(names(fields), width = -max(nchar(names(fields))))
  c(
    paste0(
      "<zuqp_result> ",
      status,
      if (isTRUE(x$success)) " (success)"
    ),
    paste0("  ", labels, "  ", fields)
  )
}

#' @rdname format.zuqp_result
#' @export
print.zuqp_result <- function(x, ...) {
  cat(format(x, ...), sep = "\n")
  invisible(x)
}

# Numbers for a summary line: at most 8 of them, else the first 6 and how
# many there are; with their names, if they have any.
zqp_format_numbers <- function(v, digits) {
  n <- length(v)
  shown <- if (n > 8) v[1:6] else v
  # One at a time, so that one large or small value does not put the others
  # in scientific notation too.
  text <- vapply(
    unname(shown),
    function(value) format(value, digits = digits),
    character(1)
  )
  if (!is.null(names(shown))) {
    text <- paste0(names(shown), " = ", text)
  }
  paste0(
    paste(text, collapse = if (is.null(names(shown))) " " else ", "),
    if (n > 8) paste0(" ... (", n, " values)")
  )
}
