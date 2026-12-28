lib <- commandArgs(TRUE)[1]
suppressMessages(library(zuqp, lib.loc = lib))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
Hs <- list(`diag(0,1,0)` = diag(c(0, 1, 0)), `diag(1,0,0)` = diag(c(1, 0, 0)), `NULL` = NULL)
tab <- NULL
for (h in names(Hs)) for (b3 in c(125, 1e3, 1e5, 1e6, 1e7)) for (s in c(1, 1e-1, 1e-2, 1e-4, 1e-6, 1e-7)) for (box in c(FALSE, TRUE)) {
  p <- km_binary(Hs[[h]], s = s, b3 = b3, box = box)
  ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
  r <- solve_binary(p)
  w <- wrong_success(r, ora, p)
  tab <- rbind(tab, data.frame(H = h, b3 = b3, s = s, box = box, status = r$status, success = r$success, wrong = paste(w, collapse = "; ")))
}
saveRDS(tab, sprintf("work/km-grid-%s.rds", basename(lib)))
cat(basename(lib), ": cases", nrow(tab), " successes", sum(tab$success), " wrong successes", sum(nzchar(tab$wrong)), "\n")
print(tab[nzchar(tab$wrong), ], row.names = FALSE)
print(table(tab$H, tab$success))
