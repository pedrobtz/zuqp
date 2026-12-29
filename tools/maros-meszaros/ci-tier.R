# The CI tier of the Maros-Meszaros set (design section 14, D21): the dense
# problems of qpsolvers/maros_meszaros_qpbenchmark, converted here, in the
# job, and never redistributed. Run from the package root with zuqp
# installed:
#
#   Rscript tools/maros-meszaros/ci-tier.R <qpbenchmark data dir> [<summary.md>]
#
# A problem is dense when it has at most 1000 variables and at most 1000 rows
# besides its bounds: 72 problems, which must all be there. (qpbenchmark's own
# maros_meszaros_dense.py counts each finite side of a row and every bound as
# a constraint, and keeps 62 of them; the 72 include those 62.)
#
# Each is solved by qp_solve() at its default settings. It passes when the
# solve succeeds, its objective is within 1e-6 * max(1, |OPT|) of
# 00README.QP's OPT column (tools/maros-meszaros/opt.csv; 0 for HS268 and
# S268, as in the CRAN tier), and its scaled KKT residuals, computed by
# tests/testthat/helper-kkt.R with none of zuqp's code, are within 1e-6. A
# problem on expected-failures.csv must fail on the platforms its `fails_on`
# matches (a regular expression on R.version$platform), and the issue there
# says why; one that passes there fails the run, so the list cannot go
# stale, and elsewhere it must pass like any other problem. The table goes
# to <summary.md> (the job summary in CI) and to standard output; the exit
# status is 1 when any outcome is unexpected.
suppressPackageStartupMessages({
  library(zuqp)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
data_dir <- args[[1]]
summary_file <- if (length(args) == 2) args[[2]] else ""
here <- file.path("tools", "maros-meszaros")

kkt <- new.env()
sys.source(file.path("tests", "testthat", "helper-kkt.R"), envir = kkt)

opt <- utils::read.csv(file.path(here, "opt.csv"), stringsAsFactors = FALSE)
expected <- utils::read.csv(
  file.path(here, "expected-failures.csv"),
  stringsAsFactors = FALSE
)

tol_value <- 1e-6
tol_kkt <- 1e-6

infinite <- function(v) {
  v[v > 9e19] <- Inf
  v[v < -9e19] <- -Inf
  v
}

# A sparse matrix as R.matlab reads it with sparseMatrixClass = "SparseM"
# (its "Matrix" class refuses the files whose row indices are not sorted
# within a column), made dense.
dense <- function(s) {
  dims <- s@dimension
  out <- matrix(0, dims[[1]], dims[[2]])
  col <- rep(seq_len(dims[[2]]), diff(s@ia))
  out[cbind(s@ja, col)] <- s@ra
  out
}

# A .mat file of osqp_benchmarks' sif2mat.m: min 1/2 x'Px + q'x + r s.t.
# l <= A x <= u, where A's last n rows are the identity, the bounds. The
# matrices are made dense only for a dense problem.
read_problem <- function(path) {
  d <- R.matlab::readMat(path, sparseMatrixClass = "SparseM")
  n <- as.integer(d$n)
  m <- as.integer(d$m)
  stopifnot(identical(d$A@dimension, c(m, n)))
  l <- infinite(as.vector(d$l))
  u <- infinite(as.vector(d$u))
  rows <- seq_len(m - n)
  bounds <- m - n + seq_len(n)
  p <- list(
    name = sub("\\.mat$", "", basename(path)),
    f = as.vector(d$q),
    constant = if (is.null(d$r)) 0 else as.numeric(d$r),
    bl = if (length(rows)) l[rows] else NULL,
    bu = if (length(rows)) u[rows] else NULL,
    lower = l[bounds],
    upper = u[bounds]
  )
  if (n > 1000 || length(rows) > 1000) {
    return(NULL)
  }
  A <- dense(d$A)
  stopifnot(identical(unname(A[bounds, , drop = FALSE]), diag(1, n)))
  P <- dense(d$P)
  # Stored whole, not as a triangle.
  stopifnot(max(abs(P - t(P))) <= 1e-12 * max(1, abs(P)))
  p$H <- (P + t(P)) / 2
  p$A <- if (length(rows)) A[rows, , drop = FALSE] else NULL
  p
}

paths <- sort(list.files(data_dir, pattern = "\\.mat$", full.names = TRUE))
stopifnot(length(paths) == 138)

rows <- list()
for (path in paths) {
  p <- read_problem(path)
  if (is.null(p)) {
    next
  }
  n <- length(p$f)
  ref_row <- opt[opt$name == p$name, ]
  stopifnot(nrow(ref_row) == 1)
  ref <- if (p$name %in% c("HS268", "S268")) 0 else as.numeric(ref_row$opt)
  # A setup error, such as an indefinite H (zuqp#63), is a failed solve.
  time <- system.time(
    res <- tryCatch(
      qp_solve(
        p$H,
        p$f,
        A = p$A,
        bl = p$bl,
        bu = p$bu,
        lower = p$lower,
        upper = p$upper
      ),
      zuqp_setup_error = function(e) {
        list(
          status = "zuqp_setup_error",
          success = FALSE,
          value = NA_real_,
          iterations = NA_integer_
        )
      }
    )
  )[["elapsed"]]
  value <- res$value + p$constant
  error <- abs(value - ref) / max(1, abs(ref))
  k <- if (isTRUE(res$success)) {
    unlist(kkt$kkt_residuals(p, res$x, res$duals))
  } else {
    c(stationarity = NA, infeasibility = NA, complementarity = NA)
  }
  why <- character()
  if (!isTRUE(res$success)) {
    why <- c(why, paste("status", res$status))
  } else {
    if (!(error <= tol_value)) {
      why <- c(why, sprintf("objective off by %.2g", error))
    }
    if (!all(k <= tol_kkt)) {
      bad <- names(k)[!(k <= tol_kkt)]
      why <- c(why, sprintf("%s %.2g", bad, k[bad]))
    }
  }
  passed <- length(why) == 0
  entry <- expected[expected$name == p$name, ]
  xfail <- nrow(entry) == 1 && grepl(entry$fails_on, R.version$platform)
  outcome <- if (passed && !xfail) {
    "pass"
  } else if (!passed && xfail) {
    "expected failure"
  } else if (passed && xfail) {
    "UNEXPECTED PASS"
  } else {
    "FAIL"
  }
  rows[[length(rows) + 1L]] <- data.frame(
    problem = p$name,
    n = n,
    rows = if (is.null(p$A)) 0L else nrow(p$A),
    status = res$status,
    iterations = res$iterations,
    seconds = time,
    error = error,
    kkt = if (all(is.na(k))) NA else max(k),
    outcome = outcome,
    detail = paste(
      c(
        why,
        if (nrow(entry)) sprintf("#%s", entry$issue)
      ),
      collapse = "; "
    ),
    stringsAsFactors = FALSE
  )
}
table <- do.call(rbind, rows)

missing <- setdiff(expected$name, table$problem)
unexpected <- table$outcome %in% c("FAIL", "UNEXPECTED PASS")

fmt <- function(x) ifelse(is.na(x), "", formatC(x, format = "g", digits = 2))
lines <- c(
  "## Maros-Meszaros, CI tier",
  "",
  sprintf(
    "%d dense problems: %d passed, %d expected failures, %d unexpected.",
    nrow(table),
    sum(table$outcome == "pass"),
    sum(table$outcome == "expected failure"),
    sum(unexpected)
  ),
  sprintf(
    "Objective to %g x max(1, |OPT|), scaled KKT residuals to %g.",
    tol_value,
    tol_kkt
  ),
  "",
  "| Problem | n | Rows | Status | Iterations | Seconds | Objective error | KKT | Outcome | Detail |",
  "| --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | --- | --- |",
  sprintf(
    "| %s | %d | %d | %s | %d | %.3f | %s | %s | %s | %s |",
    table$problem,
    table$n,
    table$rows,
    table$status,
    table$iterations,
    table$seconds,
    fmt(table$error),
    fmt(table$kkt),
    table$outcome,
    table$detail
  )
)
if (length(missing)) {
  lines <- c(
    lines,
    "",
    sprintf(
      "On the expected-failure list but not dense: %s",
      paste(missing, collapse = ", ")
    )
  )
}
writeLines(lines)
if (nzchar(summary_file)) {
  cat(lines, file = summary_file, sep = "\n", append = TRUE)
}

ok <- nrow(table) == 72 && !any(unexpected) && !length(missing)
if (nrow(table) != 72) {
  message(sprintf("expected 72 dense problems, found %d", nrow(table)))
}
quit(status = if (ok) 0L else 1L)
