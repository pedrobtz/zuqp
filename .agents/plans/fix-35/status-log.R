# Status and success of every solve in the given test files, against an installed zuqp.
args <- commandArgs(TRUE); lib <- args[1]; out <- args[2]
.libPaths(c(lib, .libPaths()))
library(zuqp)
ns <- asNamespace("zuqp")
log <- new.env(); log$rows <- list(); log$file <- NA
rec <- function(res) { log$rows[[length(log$rows) + 1]] <- data.frame(file = log$file, i = length(log$rows) + 1, status = res$status, success = res$success, code = res$code, value = if (is.null(res$value)) NA else res$value); res }
o1 <- ns$zqp_call_solve; o2 <- ns$zqp_call_solve_model
w1 <- function(problem, settings, raw = FALSE) rec(o1(problem, settings, raw))
w2 <- function(m, call = NULL, raw = FALSE) rec(o2(m, call, raw))
unlockBinding("zqp_call_solve", ns); assign("zqp_call_solve", w1, ns)
unlockBinding("zqp_call_solve_model", ns); assign("zqp_call_solve_model", w2, ns)
Sys.setenv(NOT_CRAN = "true")
files <- c("test-binary.R", "test-semidefinite.R", "test-small-costs.R", "test-maros-meszaros.R", "test-edge.R", "test-limits.R", "test-model.R", "test-model-state.R", "test-status.R", "test-duals.R", "test-mapping.R", "test-helpers.R")
for (f in files) { log$file <- f; set.seed(1); testthat::test_file(file.path("tests/testthat", f), reporter = "silent", package = "zuqp", load_package = "installed") }
d <- do.call(rbind, log$rows); saveRDS(d, out); cat(nrow(d), "solves\n")
