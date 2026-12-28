suppressMessages(devtools::load_all(".", quiet = TRUE))
Sys.setenv(NOT_CRAN = "true")
for (f in c("test-binary-check.R", "test-model-state.R", "test-helpers.R", "test-result.R")) {
  t0 <- proc.time()[["elapsed"]]
  gctorture2(600)
  r <- testthat::test_file(file.path("tests/testthat", f), reporter = "silent", package = "zuqp", load_package = "none")
  gctorture2(0)
  d <- as.data.frame(r)
  cat(sprintf("%s: %.1f s, failed %d, errors %d\n", f, proc.time()[["elapsed"]] - t0, sum(d$failed), sum(d$error)))
}
