suppressMessages(devtools::load_all(".", quiet = TRUE))
for (f in list.files("tests/testthat", "^helper-.*\\.R$", full.names = TRUE)) sys.source(f, envir = globalenv())
Hs <- list(`diag(0,1,0)` = diag(c(0, 1, 0)))
for (mult in c(0.01, 1, 100, 1e4)) {
  Sys.setenv(ZQP_DELTA_MULT = mult)
  tab <- NULL
  for (b3 in c(125, 1e3, 1e5, 1e6, 1e7)) for (s in c(1, 1e-1, 1e-2, 1e-4, 1e-6, 1e-7)) for (box in c(FALSE, TRUE)) {
    p <- km_binary(Hs[[1]], s = s, b3 = b3, box = box); ora <- enumerate_binaries(p, p$binary, leaf = km_leaf)
    r <- solve_binary(p); tab <- rbind(tab, data.frame(b3, s, box, success = r$success, wrong = length(wrong_success(r, ora, p)) > 0, nodes = r$nodes, status = r$status))
  }
  set.seed(5); w2 <- 0; ns2 <- 0; nodes2 <- 0
  for (j in 1:120) { p <- random_miqp(n = 6, nb = 3, r = 3, zero_one = TRUE); p$H[1:3, ] <- 0; p$H[, 1:3] <- 0; p$f <- p$f * c(1, 1e-2, 1e-4, 1e-6)[(j %% 4) + 1]
    ora <- tryCatch(enumerate_binaries(p, p$binary, leaf = indicator_leaf), error = function(e) NULL); if (is.null(ora)) next
    r <- solve_binary(p); w2 <- w2 + (length(wrong_success(r, ora, p)) > 0); ns2 <- ns2 + !isTRUE(r$success); nodes2 <- nodes2 + r$nodes }
  cat(sprintf("mult %g: KM diag(0,1,0) 60 cases: success %d, wrong %d, nodes %d, cycling %d | S2 120: wrong %d, no success %d, nodes %d\n", mult, sum(tab$success), sum(tab$wrong & tab$success), sum(tab$nodes), sum(tab$status == "cycling"), w2, ns2, nodes2))
}
