lib <- commandArgs(TRUE)[1]
suppressMessages(library(zuqp, lib.loc = lib))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
Hs <- list(`diag(0,1,0)` = diag(c(0, 1, 0)), `diag(1,0,0)` = diag(c(1, 0, 0)), `NULL` = NULL)
for (h in names(Hs)) for (b3 in c(125, 1e5, 1e6, 1e7)) {
  p <- km_binary(Hs[[h]], s = 1, b3 = b3, box = TRUE)
  r <- solve_binary(p); ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
  viol <- max(0, p$lower - r$x, r$x - p$upper, p$A %*% r$x - p$bu)
  cat(sprintf("%-12s b3=%-6g %-16s success=%-5s x1=%-10.4g x3=%-12.8g viol=%-9.3g err=%.2g\n", h, b3, r$status, r$success, r$x[1], r$x[3], viol, (r$value - ora$value) / abs(ora$value)))
}
