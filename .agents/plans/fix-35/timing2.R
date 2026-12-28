lib <- commandArgs(TRUE)[1]
suppressMessages(library(zuqp, lib.loc = lib))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
set.seed(20)
ps <- lapply(1:20, function(j) random_miqp(n = 20, nb = 4, r = 6, rank = 10))
leaf <- sapply(ps, function(p) as.numeric(bench::mark(qp_solve(p$H, p$f, A = p$A, bl = p$bl, bu = p$bu, lower = p$lower, upper = p$upper), min_iterations = 200, check = FALSE, filter_gc = FALSE)$median) * 1e3)
pd <- sapply(ps, function(p) { H <- p$H + diag(20); as.numeric(bench::mark(qp_solve(H, p$f, A = p$A, bl = p$bl, bu = p$bu, lower = p$lower, upper = p$upper), min_iterations = 200, check = FALSE, filter_gc = FALSE)$median) * 1e3 })
cat(basename(lib), "continuous singular ms", median(leaf), " continuous PD ms", median(pd), "\n")
