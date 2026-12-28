# delta for exact regularisation, against the indicator family (S2) and KM: main lib, R-level regularisation.
source("work/proto.R")
set.seed(5)
ps <- lapply(1:240, function(j) { p <- random_miqp(n = 6, nb = 3, r = 3, zero_one = TRUE)
  p$H[1:3, ] <- 0; p$H[, 1:3] <- 0; sc <- c(1, 1e-2, 1e-4, 1e-6)[(j %% 4) + 1]; p$f <- p$f * sc; p$sc <- sc; p })
oras <- lapply(ps, function(p) tryCatch(enumerate_binaries(p, p$binary, leaf = highs_leaf), error = function(e) NULL))
for (mult in c(1e-4, 1e-2, 1, 1e2, 1e4)) {
  wrong <- 0; nosucc <- 0; codes <- integer()
  for (j in seq_along(ps)) {
    p <- ps[[j]]; ora <- oras[[j]]; if (is.null(ora)) next
    pr <- exact_reg(p, delta = mult * max(diag(p$H)))
    r <- solve_binary(pr); codes <- c(codes, r$code)
    if (!isTRUE(r$success)) { nosucc <- nosucc + 1; next }
    v <- objective(p, r$x)
    if ((v - ora$value) / abs(ora$value) > 1e-8) wrong <- wrong + 1
  }
  cat(sprintf("delta = %g * max diag(H): wrong successes %d, no success %d; codes %s\n", mult, wrong, nosucc, paste(names(table(codes)), table(codes), sep = ":", collapse = " ")))
}
