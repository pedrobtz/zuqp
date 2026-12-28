# Conditions (design section 10). Errors inherit zuqp_error and warnings
# zuqp_warning, so a caller can catch either family; the specific class comes
# first. zuqp_invalid_model is a zuqp_invalid_argument (D22). The C code
# raises zuqp_setup_error, zuqp_alloc_error and zuqp_internal_error with the
# same classes (src/zqp_pack.c, zqp_raise()).

zqp_condition <- function(class, message, call = NULL, warning = FALSE) {
  family <- if (warning) {
    c("zuqp_warning", "warning")
  } else {
    c("zuqp_error", "error")
  }
  structure(
    class = c(class, family, "condition"),
    list(message = message, call = call)
  )
}

zqp_abort <- function(class, message, call = NULL) {
  stop(zqp_condition(class, message, call = call))
}

# Invalid input (design section 10).
zqp_invalid <- function(message, call = NULL) {
  zqp_abort("zuqp_invalid_argument", message, call = call)
}

# A model whose external pointer is null, as after readRDS() (D22): an
# invalid argument too. Models arrive in Stage 4.
zqp_invalid_model <- function(message, call = NULL) {
  zqp_abort(
    c("zuqp_invalid_model", "zuqp_invalid_argument"),
    message,
    call = call
  )
}

# Where quadprog::solve.QP() stops on inconsistent constraints, only from
# qp_solve_quadprog() (Stage 3).
zqp_infeasible <- function(message, call = NULL) {
  zqp_abort("zuqp_infeasible", message, call = call)
}

# zuqp_setup_error (a setup DAQP refuses with a flag other than -1),
# zuqp_alloc_error (memory DAQP or a model could not allocate, zuqp#38) and
# zuqp_internal_error (zuqp's own bug) are raised from C, by zqp_raise() in
# src/zqp_pack.c, with the classes zqp_condition() gives.

zqp_warn <- function(class, message, call = NULL) {
  warning(zqp_condition(class, message, call = call, warning = TRUE))
}

# A number as text for a message: sprintf() writes a full stop whatever
# OutDec says, and every digit a double needs.
zqp_num <- function(x) {
  sprintf("%.15g", x)
}
