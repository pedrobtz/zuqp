suppressMessages(devtools::load_all(".", quiet = TRUE))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
Hs <- list(`diag(0,1,0)` = diag(c(0, 1, 0)), `diag(1,0,0)` = diag(c(1, 0, 0)), `NULL` = NULL)
tab <- NULL
for (h in names(Hs)) for (b3 in c(125, 1e3, 1e5, 1e6, 1e7)) for (s in c(1, 1e-1, 1e-2, 1e-4, 1e-6, 1e-7)) for (box in c(FALSE, TRUE)) {
  p <- km_binary(Hs[[h]], s = s, b3 = b3, box = box)
  ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
  r <- solve_raw(p); a <- attr(r, "daqp")
  tab <- rbind(tab, data.frame(H = h, b3 = b3, s = s, box = box, status = r$status, success = r$success, right = r$success && !length(wrong_success(r, ora, p)), gap = a$resolve_gap, rcode = a$resolve_code))
}
cat("successes with gap < -1e-8 (two-sided would flag):", sum(tab$success & tab$gap < -1e-8, na.rm = TRUE), "; of them right:", sum(tab$right & tab$gap < -1e-8, na.rm = TRUE), "\n")
print(tab[tab$success & !is.na(tab$gap) & tab$gap < -1e-8, ], row.names = FALSE)
cat("no success, why: re-solve failed", sum(!tab$success & !is.na(tab$rcode) & is.na(tab$gap)), " gap > 1e-8", sum(!tab$success & tab$gap > 1e-8, na.rm = TRUE), " DAQP's own status", sum(!tab$success & is.na(tab$rcode)), "\n")
