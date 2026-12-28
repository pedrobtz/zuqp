# Prototype of the remedy for #35 (R only), for calibration.
args <- commandArgs(TRUE)
lib <- if (length(args)) args[1] else "../zuqp35-lib"
suppressMessages(library(zuqp, lib.loc = lib))
td <- "tests/testthat"
for (f in list.files(td, "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
suppressMessages(library(highs))

full_sides <- function(p) {
  n <- length(p$f); r <- if (is.null(p$A)) 0L else nrow(p$A)
  lo <- rep_len(if (is.null(p$lower)) -Inf else p$lower, n)
  up <- rep_len(if (is.null(p$upper)) Inf else p$upper, n)
  b <- p[["binary"]]; if (is.logical(b)) b <- which(b)
  free <- b[is.infinite(lo[b]) & is.infinite(up[b])]
  lo[free] <- 0; up[free] <- 1
  bl <- rep_len(if (is.null(p$bl)) -Inf else p$bl, r)
  bu <- rep_len(if (is.null(p$bu)) Inf else p$bu, r)
  list(lo = lo, up = up, bl = bl, bu = bu, b = b, br = p[["binary_rows"]])
}
terms <- function(p, x) sum(abs(p$f * x)) + if (is.null(p$H)) 0 else 0.5 * sum(abs(p$H) * outer(abs(x), abs(x)))
objective <- function(p, x) sum(p$f * x) + if (is.null(p$H)) 0 else 0.5 * sum(x * (p$H %*% x))

# The re-solve: each binary fixed at the incumbent's (nearer) side.
recheck <- function(p, r, thr = 1e-8) {
  if (!(r$code %in% c(1L, 4L))) return(list(c = list(status = 'skipped', success = NA, x = r$x), gap = NA, pass = FALSE, flag1 = FALSE, flag2 = FALSE, skipped = TRUE))
  s <- full_sides(p); b <- s$b
  lo <- s$lo; up <- s$up; bl <- s$bl; bu <- s$bu
  lo[b] <- up[b] <- ifelse(abs(r$x[b] - lo[b]) <= abs(r$x[b] - up[b]), lo[b], up[b])
  if (length(s$br)) {
    at <- as.vector(p$A %*% r$x)[s$br]
    bl[s$br] <- bu[s$br] <- ifelse(abs(at - s$bl[s$br]) <= abs(at - s$bu[s$br]), s$bl[s$br], s$bu[s$br])
  }
  c <- qp_solve(p$H, p$f, A = p$A, bl = if (length(bl)) bl, bu = if (length(bu)) bu, lower = lo, upper = up)
  sc <- if (isTRUE(c$code > 0)) max(terms(p, r$x), terms(p, c$x)) else terms(p, r$x)
  gap <- if (isTRUE(c$code > 0)) (r$value - c$value) / max(sc, .Machine$double.xmin) else NA
  if (isTRUE(sc == 0)) gap <- 0
  list(c = c, gap = gap, pass = isTRUE(c$success),
       flag1 = !isTRUE(c$success) || isTRUE(gap > thr),
       flag2 = !isTRUE(c$success) || isTRUE(abs(gap) > thr))
}

# Exact regularisation of binaries with no curvature (H's row all zero).
exact_reg <- function(p, delta = NULL) {
  if (is.null(p$H)) return(p)
  s <- full_sides(p); b <- s$b
  b <- b[apply(p$H[b, , drop = FALSE] == 0, 1, all)]
  if (!length(b)) return(p)
  if (is.null(delta)) delta <- max(diag(p$H))
  if (!(delta > 0)) return(p)
  p$H[cbind(b, b)] <- delta
  p$f[b] <- p$f[b] - delta * (s$lo[b] + s$up[b]) / 2
  p$const <- sum(delta * s$lo[b] * s$up[b] / 2)
  p$reg <- b
  p
}

# HiGHS leaf (QP or LP), trusted only with a relative KKT certificate.
highs_leaf <- function(problem) {
  n <- length(problem$f); A <- problem$A
  ctl <- highs_control(primal_feasibility_tolerance = 1e-10, dual_feasibility_tolerance = 1e-10)
  r <- tryCatch(highs_solve(Q = problem$H, L = problem$f, lower = problem$lower, upper = problem$upper,
                   A = A, lhs = problem$bl, rhs = problem$bu, control = ctl), error = function(e) NULL)
  if (is.null(r)) stop("highs failed")
  if (r$status_message == "Infeasible") return(NULL)
  if (r$status_message != "Optimal") stop("highs: ", r$status_message)
  x <- r$primal_solution
  list(x = x, value = objective(problem, x))
}
