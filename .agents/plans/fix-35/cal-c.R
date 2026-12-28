# Calibration of the C re-solve check (fix build, load_all): gap, D23 and error per problem.
fam <- commandArgs(TRUE)[1]; N <- as.integer(commandArgs(TRUE)[2]); seed <- as.integer(commandArgs(TRUE)[3])
lib <- commandArgs(TRUE)[4]
if (is.na(lib)) suppressMessages(devtools::load_all(".", quiet = TRUE)) else {
  suppressMessages(library(zuqp, lib.loc = lib)); attach(as.list(asNamespace("zuqp"), all.names = TRUE), name = "zuqp_internals") }
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
suppressMessages(library(highs))
objective <- function(p, x) sum(p$f * x) + if (is.null(p$H)) 0 else 0.5 * sum(x * (p$H %*% x))
highs_leaf <- function(problem) {
  ctl <- highs_control(primal_feasibility_tolerance = 1e-10, dual_feasibility_tolerance = 1e-10, time_limit = 20)
  r <- highs_solve(Q = problem$H, L = problem$f, lower = problem$lower, upper = problem$upper,
    A = problem$A, lhs = problem$bl, rhs = problem$bu, control = ctl)
  if (r$status_message == "Infeasible") return(NULL)
  if (r$status_message != "Optimal") stop("highs: ", r$status_message)
  list(x = r$primal_solution, value = objective(problem, r$primal_solution))
}
gen <- switch(fam,
  S1 = function(j) { n <- sample(4:8, 1); nb <- sample(1:3, 1); rk <- sample(1:(n - 1), 1)
    p <- random_miqp(n = n, nb = nb, r = 2, rank = rk); sc <- c(1, 1e-3, 1e-6)[(j %% 3) + 1]; p$f <- p$f * sc; p$sc <- sc; p },
  S2 = function(j) { p <- random_miqp(n = 6, nb = 3, r = 3, zero_one = TRUE)
    p$H[1:3, ] <- 0; p$H[, 1:3] <- 0; sc <- c(1, 1e-2, 1e-4, 1e-6)[(j %% 4) + 1]; p$f <- p$f * sc; p$sc <- sc; p },
  S3 = function(j) { n <- sample(4:8, 1); nb <- sample(1:3, 1)
    p <- random_miqp(n = n, nb = nb, r = 2); p$H <- NULL; sc <- c(1, 1e-3, 1e-6)[(j %% 3) + 1]; p$f <- p$f * sc; p$sc <- sc; p },
  N20 = function(j) { p <- random_miqp(n = 20, nb = 4, r = 6); p$sc <- 1; p })
set.seed(seed)
out <- NULL
for (j in seq_len(N)) {
  p <- gen(j)
  ora <- tryCatch(enumerate_binaries(p, p$binary, leaf = highs_leaf), error = function(e) NULL)
  r <- solve_raw(p); a <- attr(r, "daqp")
  err <- if (is.null(ora) || !(r$code > 0)) NA else (r$value - ora$value) / max(abs(ora$value), 1e-300)
  out <- rbind(out, data.frame(j = j, sc = p$sc, code = r$code, status = r$status, success = r$success,
    err = err, v_daqp = objective(p, a$x), terms = sum(abs(p$f * a$x)) + if (is.null(p$H)) 0 else 0.5 * sum(abs(p$H) * outer(abs(a$x), abs(a$x))), ora = if (is.null(ora)) NA else ora$value, viol = if (r$code > 0) max(0, p$lower - r$x, r$x - p$upper, p$A %*% r$x - p$bu, p$bl - p$A %*% r$x) else NA, rcode = a$resolve_code, gap = a$resolve_gap, kkt = a$resolve_kkt, kept = a$resolve_kept))
}
saveRDS(out, sprintf("work/calc-%s-%d%s.rds", fam, seed, if (is.na(lib)) "" else "-lib"))
cat("max violation among successes:", max(out$viol[out$success], na.rm = TRUE), "\n")
cat("family", fam, "N", N, "seed", seed, "; oracle NA:", sum(is.na(out$err) & out$code > 0), "\n")
print(table(out$sc, out$status))
d <- out[!is.na(out$err), ]
right <- abs(d$err) <= 1e-8 & d$code %in% c(1, 4)
cat("right DAQP results:", sum(right), "; flagged among them:", sum(right & !d$success), "\n")
cat("max |gap| among right & re-solved:", max(abs(d$gap[right & !is.na(d$gap)])), "\n")
cat("quantiles |gap| (right):\n"); print(quantile(abs(d$gap[right & !is.na(d$gap)]), c(.5, .9, .99, 1)))
cat("wrong successes (err > 1e-8):", sum(d$success & d$err > 1e-8), "; max err among successes", max(c(-Inf, d$err[d$success])), "\n")
print(d[d$success & d$err > 1e-8, ])
cat("flagged results:\n"); print(d[!d$success & d$code %in% c(1, 4), ])
