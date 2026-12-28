# Every re-solve the suite makes, logged: its outcome and gap, with the result's status.
devtools::load_all(".", quiet = TRUE)
ns <- asNamespace("zuqp")
log <- new.env(); log$rows <- list(); log$file <- NA_character_
logit <- function(res, raw) {
  a <- attr(res, "daqp")
  if (!is.na(a$resolve_code)) {
    log$rows[[length(log$rows) + 1]] <- data.frame(file = log$file, code = res$code, rcode = a$resolve_code,
      gap = a$resolve_gap, kkt = a$resolve_kkt, kept = a$resolve_kept, success = res$success, status = res$status)
  }
  if (!raw) attr(res, "daqp") <- NULL
  res
}
o1 <- ns$zqp_call_solve; o2 <- ns$zqp_call_solve_model
w1 <- function(problem, settings, raw = FALSE) logit(o1(problem, settings, raw = TRUE), raw)
w2 <- function(m, call = NULL, raw = FALSE) logit(o2(m, call, raw = TRUE), raw)
environment(w1) <- environment(w2) <- environment()
unlockBinding("zqp_call_solve", ns); assign("zqp_call_solve", w1, ns)
unlockBinding("zqp_call_solve_model", ns); assign("zqp_call_solve_model", w2, ns)
Sys.setenv(NOT_CRAN = "true")
for (f in list.files("tests/testthat", "^test-.*\\.R$", full.names = TRUE)) {
  log$file <- basename(f)
  testthat::test_file(f, reporter = "silent", package = "zuqp", load_package = "none")
}
d <- do.call(rbind, log$rows)
saveRDS(d, "work/cal-suite.rds")
cat("re-solves:", nrow(d), "\n"); print(table(d$file, d$status))
cat("flagged (gap > 1e-8 or failed):\n"); print(d[is.na(d$gap) | d$gap > 1e-8, ])
cat("max |gap| among passes:", max(abs(d$gap[!is.na(d$gap) & d$gap <= 1e-8])), "\n")
cat("max gap:", max(d$gap, na.rm = TRUE), " min gap:", min(d$gap, na.rm = TRUE), "\n")
print(tapply(abs(d$gap), d$file, max, na.rm = TRUE))
