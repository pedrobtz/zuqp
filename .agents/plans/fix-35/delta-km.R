source("work/proto.R")
for (mult in c(1e-4, 1e-2, 1, 1e2, 1e4)) {
  out <- character()
  for (b3 in c(125, 1e5, 1e6, 1e7)) for (s in c(1, 1e-2, 1e-4, 1e-6, 1e-7)) for (box in c(FALSE, TRUE)) {
    p <- km_binary(diag(c(0, 1, 0)), s = s, b3 = b3, box = box)
    ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
    pr <- exact_reg(p, delta = mult)
    r <- solve_binary(pr)
    if (r$code > 0) r$value <- objective(p, r$x)
    k <- recheck(p, r)
    succ <- isTRUE(r$success) && !k$flag1
    x <- if (isTRUE(k$pass)) k$c$x else r$x
    if (succ) { v <- objective(p, x); viol <- max(0, p$lower - x, x - rep_len(p$upper, 3), p$A %*% x - p$bu)
      if ((v - ora$value) / abs(ora$value) > 1e-8 || viol > 1e-7 * max(1, b3)) out <- c(out, sprintf("b3 %g s %g box %d: err %.2g viol %.2g", b3, s, box, (v - ora$value) / abs(ora$value), viol)) }
    else out <- c(out, sprintf("[no success: b3 %g s %g box %d %s]", b3, s, box, r$status))
  }
  cat("delta =", mult, "(max diag 1):", length(grep("^b3", out)), "wrong successes;", length(grep("no success", out)), "no success\n"); cat(paste0("  ", out, "\n"), sep = "")
}
