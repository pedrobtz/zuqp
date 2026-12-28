# Time of a solve with 4 binaries at n = 20, H of rank 10 (the proximal path), main vs fix.
lib <- commandArgs(TRUE)[1]
suppressMessages(library(zuqp, lib.loc = lib))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
set.seed(20)
ps <- lapply(1:20, function(j) random_miqp(n = 20, nb = 4, r = 6, rank = 10))
t <- sapply(ps, function(p) { r <- bench::mark(solve_binary(p), min_iterations = 50, check = FALSE, filter_gc = FALSE); as.numeric(r$median) * 1e3 })
leaf <- sapply(ps, function(p) { lo <- p$lower; up <- p$upper; b <- p$binary; r <- solve_binary(p); lo[b] <- up[b] <- ifelse(abs(r$x[b]-lo[b]) <= abs(r$x[b]-up[b]), lo[b], up[b])
  as.numeric(bench::mark(qp_solve(p$H, p$f, A = p$A, bl = p$bl, bu = p$bu, lower = lo, upper = up), min_iterations = 50, check = FALSE, filter_gc = FALSE)$median) * 1e3 })
st <- sapply(ps, function(p) solve_binary(p)$status)
saveRDS(list(t = t, leaf = leaf, st = st), sprintf("work/timing-%s.rds", basename(lib)))
cat(lib, ": median solve ms", median(t), " leaf solve ms (qp_solve)", median(leaf), "\n"); print(table(st))
