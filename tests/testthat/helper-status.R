# Design section 5's status table, as the tests' oracle: DAQP's exit flag,
# its macro in constants.h (without DAQP_EXIT_), and zuqp's status.
design_statuses <- function() {
  data.frame(
    code = c(5L, 4L, 3L, 2L, 1L, -1L, -2L, -3L, -4L, -5L, -6L, -7L, -8L),
    macro = c(
      "FEASIBLE",
      "OPTIMAL_INEXACT",
      "CONSTRAINED_POINT",
      "SOFT_OPTIMAL",
      "OPTIMAL",
      "INFEASIBLE",
      "CYCLE",
      "UNBOUNDED",
      "ITERLIMIT",
      "NONCONVEX",
      "OVERDETERMINED_INITIAL",
      "TIMELIMIT",
      "UNSUPPORTED"
    ),
    status = c(
      "feasible",
      "optimal_inexact",
      "constrained_point",
      "soft_optimal",
      "optimal",
      "infeasible",
      "cycling",
      "unbounded",
      "iteration_limit",
      "nonconvex",
      "overdetermined_initial",
      "time_limit",
      "unsupported"
    ),
    stringsAsFactors = FALSE
  )
}

# min 1/2 |x|^2 - x1 - x2 on [0, 0.5] x [0, 2]: x = (0.5, 1), the upper
# bound on x1 active.
box_problem <- function() {
  qp_problem(diag(2), c(-1, -1), lower = c(0, 0), upper = c(0.5, 2))
}
