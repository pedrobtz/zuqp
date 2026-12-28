source("work/proto.R")
fam <- commandArgs(TRUE)[2]
gen <- switch(fam,
  S1 = function(j) { n <- sample(4:8, 1); nb <- sample(1:3, 1); rk <- sample(1:(n - 1), 1)
    p <- random_miqp(n = n, nb = nb, r = 2, rank = rk); p$f <- p$f * c(1, 1e-3, 1e-6)[(j %% 3) + 1]; p$sc <- c(1, 1e-3, 1e-6)[(j %% 3) + 1]; p },
  S2 = function(j) { p <- random_miqp(n = 6, nb = 3, r = 3, zero_one = TRUE)
    p$H[1:3, ] <- 0; p$H[, 1:3] <- 0; sc <- c(1, 1e-2, 1e-4, 1e-6)[(j %% 4) + 1]; p$f <- p$f * sc; p$sc <- sc; p },
  S3 = function(j) { n <- sample(4:8, 1); nb <- sample(1:3, 1)
    p <- random_miqp(n = n, nb = nb, r = 2); p$H <- NULL; sc <- c(1, 1e-3, 1e-6)[(j %% 3) + 1]; p$f <- p$f * sc; p$sc <- sc; p },
  S4 = function(j) { n <- sample(4:8, 1); nb <- sample(1:3, 1); rk <- sample(1:(n - 1), 1)
    p <- random_miqp(n = n, nb = nb, r = 2, rank = rk); p$sc <- 1; p })
N <- as.integer(commandArgs(TRUE)[3]); seed <- as.integer(commandArgs(TRUE)[4])
set.seed(seed)
out <- NULL
for (j in seq_len(N)) {
  p <- gen(j)
  ora <- tryCatch(enumerate_binaries(p, p$binary, leaf = highs_leaf), error = function(e) NULL)
  for (reg in c(FALSE, TRUE)) {
    pr <- if (reg) exact_reg(p) else p
    if (reg && is.null(pr$reg)) { next }
    r <- solve_binary(pr)
    if (r$code > 0) r$value <- objective(p, r$x)
    k <- recheck(p, r)
    rep_x <- if (isTRUE(k$pass)) k$c$x else r$x
    rv <- if (r$code > 0) objective(p, rep_x) else NA
    e <- function(v) if (is.null(ora) || is.na(v)) NA else (v - ora$value) / max(abs(ora$value), 1e-300)
    viol <- function(x) { s <- full_sides(p); max(0, s$lo - x, x - s$up, if (!is.null(p$A)) c(s$bl - p$A %*% x, p$A %*% x - s$bu)) }
    out <- rbind(out, data.frame(j = j, sc = p$sc, reg = reg, code = r$code, succ = r$success,
      err = e(r$value), skipped = isTRUE(k$skipped), pass = k$pass, gap = k$gap, flag1 = k$flag1, flag2 = k$flag2,
      rerr = e(rv), viol = if (r$code > 0) viol(r$x) else NA, rviol = if (r$code > 0) viol(rep_x) else NA,
      nb = length(p$binary), n = length(p$f)))
  }
}
saveRDS(out, sprintf("work/cal-%s-%d.rds", fam, seed))
cat("family", fam, "N", N, "oracle NA:", sum(is.na(out$err) & out$code > 0), "\n")
for (rg in c(FALSE, TRUE)) {
  d <- out[out$reg == rg & !is.na(out$err), ]
  if (!nrow(d)) next
  cat("\n== reg =", rg, "rows", nrow(d), "\n")
  d$wrong <- d$err > 1e-8 | !(d$code %in% c(1, 4))
  d$right <- d$succ & abs(d$err) <= 1e-8
  print(with(d, table(scale = sc, code = code)))
  cat("DAQP success & wrong (err > 1e-8):\n"); print(with(d[d$succ, ], table(scale = sc, wrong = err > 1e-8)))
  cat("correct DAQP results: max |gap|", max(abs(d$gap[d$right]), na.rm = TRUE), "; flagged one-sided", sum(d$flag1[d$right]), "two-sided", sum(d$flag2[d$right]), " (re-solve failed D23:", sum(!d$pass[d$right]), ")\n")
  cat("  by scale, flagged one/two among right:\n"); print(with(d[d$right, ], table(sc, flag1)))
  d$out1 <- d$succ & !d$flag1; d$out2 <- d$succ & !d$flag2
  cat("reported success & err > 1e-8: one-sided", sum(d$out1 & d$rerr > 1e-8), " two-sided", sum(d$out2 & d$rerr > 1e-8), "; max rerr among success one", max(c(-Inf, d$rerr[d$out1])), " two", max(c(-Inf, d$rerr[d$out2])), "\n")
  cat("reported success & err > 1e-6: one-sided", sum(d$out1 & d$rerr > 1e-6), " two-sided", sum(d$out2 & d$rerr > 1e-6), "\n")
  cat("reported success: one-sided", sum(d$out1), "two", sum(d$out2), "of", nrow(d), "; max viol reported one", max(c(0, d$rviol[d$out1])), "\n")
  cat("DAQP succ & viol > 1e-6:", sum(d$succ & d$viol > 1e-6, na.rm=TRUE), "\n")
}
