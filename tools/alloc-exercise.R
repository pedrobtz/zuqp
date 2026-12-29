# The workload of .github/workflows/alloc-failure.yaml (roadmap Stage 7):
# r-actions' alloc-failure.yml runs it once per allocation, failing a
# different one each time. Every path of zuqp's .Call routines is taken
# once: a one-shot QP, the quadprog front end, a branch and bound, one whose
# leaf one flip away can be better (zuqp#40), a scaled LP (D23), polish (D20),
# and a model through its updates, its solves and its finalizer. Each
# result is checked against its answer worked out by hand, so a failure
# that is swallowed and leaves a wrong result stops the run as surely as
# one that raises.
#
#   Rscript tools/alloc-exercise.R           the workload
#   Rscript tools/alloc-exercise.R startup   everything before it, for the
#                                            sweep's baseline
#
# A failed allocation must end the run with R's error, never a signal: an
# R error that unwinds out of zuqp's C must leave nothing DAQP owns behind
# (design section 12). The output names the step that failed.
args <- commandArgs(trailingOnly = TRUE)

library(zuqp)

# Load R's LAPACK module now, before the startup cut, so that its dlopen
# is counted in the baseline and not swept: a failed allocation there ends
# with "LAPACK routines cannot be loaded", which is R's loader, not zuqp.
invisible(chol(matrix(1)))

near <- function(a, b, tol = 1e-8) {
  isTRUE(all(abs(a - b) <= tol * (1 + abs(b))))
}

# min 1/2 ||x||^2 - x1 - x2 over x1 + x2 <= 1, 0 <= x <= 2:
# x = (1/2, 1/2), value -3/4, the row's dual 1/2.
H <- diag(2)
f <- c(-1, -1)
A <- matrix(1, 1, 2)

steps <- list(
  qp = function() {
    r <- qp_solve(H, f, A = A, bl = -Inf, bu = 1, lower = 0, upper = 2)
    stopifnot(
      identical(r$status, "optimal"),
      near(r$x, c(0.5, 0.5)),
      near(r$value, -0.75),
      near(r$duals[[3]], 0.5)
    )
    stopifnot(length(capture.output(print(r))) > 0)
  },
  quadprog = function() {
    r <- qp_solve_quadprog(H, -f, cbind(c(-1, -1)), -1)
    stopifnot(near(r$solution, c(0.5, 0.5)), near(r$value, -0.75))
  },
  # max 5 x1 + 4 x2 + 3 x3 over 2 x1 + 3 x2 + x3 <= 4, x binary: of the
  # subsets that fit, {1, 3} weighs 3 and is worth 8, the most.
  binary = function() {
    r <- qp_solve(
      NULL,
      -c(5, 4, 3),
      A = rbind(c(2, 3, 1)),
      bl = -Inf,
      bu = 4,
      lower = 0,
      upper = 1,
      binary = 1:3
    )
    stopifnot(identical(r$status, "optimal"), near(r$x, c(1, 0, 1)))
    stopifnot(near(r$value, -8))
  },
  # Klee and Minty's cube for n = 3 with x1 binary, H = diag(0, 1, 0), the
  # last row's side and x3's bound 1e7, costs times 1e-2 (zuqp#40): the
  # incumbent's leaf is re-solved, and where DAQP's tree picks x1 = 1
  # (macOS arm64) the leaf one flip away, x = (0, 0, 1e7), is better
  # (helper-binary.R's km_leaf()).
  flips = function() {
    r <- qp_solve(
      diag(c(0, 1, 0)),
      -1e-2 * c(4, 2, 1),
      A = rbind(c(1, 0, 0), c(4, 1, 0), c(8, 4, 1)),
      bl = -Inf,
      bu = c(5, 25, 1e7),
      lower = 0,
      upper = c(1, Inf, 1e7),
      binary = 1L
    )
    stopifnot(identical(r$status, "optimal"), near(r$x, c(0, 0, 1e7), 1e-6))
  },
  # max x1 + 2 x2 over x1 + x2 <= 1, 0 <= x <= 1, with costs of 1e-8: an LP
  # scaled by a power of two (D23). x = (0, 1).
  small_costs = function() {
    r <- qp_solve(
      NULL,
      -1e-8 * c(1, 2),
      A = A,
      bl = -Inf,
      bu = 1,
      lower = 0,
      upper = 1
    )
    stopifnot(identical(r$status, "optimal"), near(r$x, c(0, 1)))
    stopifnot(near(r$value, -2e-8))
  },
  # min 1/2 x1^2 - x1 + x2 over x2 >= 0, H singular: x = (1, 0), polished.
  polish = function() {
    r <- qp_solve(
      diag(c(1, 0)),
      c(-1, 1),
      lower = c(-Inf, 0),
      settings = qp_settings(polish = TRUE)
    )
    stopifnot(isTRUE(r$success), near(r$x, c(1, 0), 1e-6))
  },
  # A model of the first problem; then f = (-1, 0), whose minimiser (1, 0)
  # meets the row; then the row's upper side 1/2, which holds x2 at its
  # bound 0 and x1 at 1/2. Then the model is collected.
  model = function() {
    m <- qp_model(H, f, A = A, bl = -Inf, bu = 1, lower = 0, upper = 2)
    stopifnot(near(qp_solve_model(m)$x, c(0.5, 0.5)))
    qp_update(m, f = c(-1, 0))
    stopifnot(near(qp_solve_model(m)$x, c(1, 0)))
    qp_update(m, bu = 0.5)
    stopifnot(near(qp_solve_model(m)$x, c(0.5, 0)))
    stopifnot(length(format(m)) == 3)
    rm(m)
    invisible(gc())
  }
)

if (identical(args, "startup")) {
  quit(status = 0)
}

for (step in names(steps)) {
  tryCatch(
    steps[[step]](),
    error = function(e) {
      cat(
        "zuqp alloc-exercise failed in ",
        step,
        ": ",
        conditionMessage(e),
        "\n",
        sep = ""
      )
      quit(status = 1)
    }
  )
}
cat("zuqp alloc-exercise: every step gave its known answer\n")
