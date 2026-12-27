# Writes the CRAN tier of the Maros-Meszaros set from what make-fixture
# decoded, and its PROVENANCE. Run by make-fixture:
#
#   Rscript fixture.R <work> <fixtures dir> <SIF commit> <SIFDecode tag> <CUTEst tag>
#
# Each problem becomes, in zuqp's terms (design section 6),
#
#   min 1/2 x'Hx + f'x + constant  s.t.  lower <= x <= upper,  bl <= A x <= bu
#
# with CUTEst's 1e20 read as infinite. Nothing is written unless every problem
# passes two checks: CUTEst's values at a second point x1 equal the quadratic
# and linear model built at 0 (so the objective is quadratic and the
# constraints linear, and the model is the problem), and a reference solver,
# clarabel, reaches 00README.QP's OPT to 1e-6 relative.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5)
work <- args[[1]]
fixtures <- args[[2]]
here <- dirname(normalizePath(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)
)))

opt <- utils::read.csv(
  file.path(here, "opt.csv"),
  colClasses = c(opt = "character"),
  stringsAsFactors = FALSE
)
files <- utils::read.delim(
  file.path(work, "files.tsv"),
  header = FALSE,
  col.names = c("name", "file", "param", "sha256"),
  colClasses = "character"
)

read_dump <- function(path) {
  lines <- readLines(path)
  out <- list()
  i <- 1L
  while (i <= length(lines)) {
    head <- strsplit(trimws(lines[[i]]), " +")[[1]]
    if (head[[1]] == "dims") {
      out$n <- as.integer(head[[2]])
      out$m <- as.integer(head[[3]])
      i <- i + 1L
      next
    }
    k <- as.integer(head[[2]])
    out[[head[[1]]]] <- as.numeric(lines[i + seq_len(k)])
    i <- i + k + 1L
  }
  out
}

infinite <- function(v) {
  v[v >= 1e20] <- Inf
  v[v <= -1e20] <- -Inf
  v
}

from_cutest <- function(name) {
  d <- read_dump(file.path(work, "dump", paste0(name, ".txt")))
  n <- d$n
  m <- d$m
  H <- matrix(d$H, n, n)
  stopifnot(max(abs(H - t(H))) <= 1e-14 * max(1, abs(H)))
  H <- (H + t(H)) / 2
  model_f <- d$f0 + sum(d$g * d$x1) + sum(d$x1 * (H %*% d$x1)) / 2
  stopifnot(
    abs(model_f - d$f1) <= 1e-12 * max(1, abs(d$f1), abs(d$f0))
  )
  p <- list(
    name = name,
    H = H,
    f = d$g,
    constant = d$f0,
    lower = infinite(d$xl),
    upper = infinite(d$xu)
  )
  if (m > 0) {
    stopifnot(all(d$linear == 1))
    J <- matrix(d$J, m, n)
    model_c <- d$c0 + as.vector(J %*% d$x1)
    stopifnot(all(
      abs(model_c - d$c1) <= 1e-12 * pmax(1, abs(d$c1), abs(d$c0))
    ))
    cl <- infinite(d$cl)
    cu <- infinite(d$cu)
    # CUTEst's rows are cl <= c0 + J x <= cu.
    p$A <- J
    p$bl <- cl - d$c0
    p$bu <- cu - d$c0
    eq <- d$equality == 1
    stopifnot(identical(eq, cl == cu))
  }
  p
}

# QPTEST, the small example of section 2 of Maros and Meszaros (1999), "A
# repository of convex quadratic programming problems", transcribed from the
# set's QPTEST file (in QPS form, nothing to decode):
#
#   min 1.5 x1 - 2 x2 + 1/2 (8 x1^2 + 4 x1 x2 + 10 x2^2)
#   s.t. 2 x1 + x2 >= 2,  -x1 + 2 x2 <= 6,  0 <= x1 <= 20,  x2 >= 0
qptest <- list(
  name = "QPTEST",
  H = matrix(c(8, 2, 2, 10), 2, 2),
  f = c(1.5, -2),
  constant = 0,
  lower = c(0, 0),
  upper = c(20, Inf),
  A = rbind(c(2, 1), c(-1, 2)),
  bl = c(2, -Inf),
  bu = c(Inf, 6)
)

problems <- c(lapply(files$name, from_cutest), list(qptest))
names(problems) <- vapply(problems, `[[`, "", "name")

# The reference objective: 00README.QP's OPT, but 0 for HS268 and S268,
# whose optimum is 0 where the README lists 5.7e-7 (design section 14).
for (nm in names(problems)) {
  row <- opt[opt$name == nm, ]
  stopifnot(nrow(row) == 1, row$origin %in% c("CUTE", "paper"))
  # The decoded problem has the README's N variables and M rows.
  p <- problems[[nm]]
  stopifnot(
    length(p$f) == row$n,
    (if (is.null(p$A)) 0L else nrow(p$A)) == row$m
  )
  ref <- as.numeric(row$opt)
  if (nm %in% c("HS268", "S268")) {
    ref <- 0
  }
  problems[[nm]]$opt <- ref
  problems[[nm]]$readme_opt <- row$opt
}

# The reference solve, by clarabel: min 1/2 x'Px + q'x s.t. Ax + s = b, s
# in the zero cone (equalities) or the nonnegative orthant.
clarabel_value <- function(p) {
  n <- length(p$f)
  rows <- list()
  rhs <- numeric()
  add <- function(M, b) {
    keep <- is.finite(b)
    rows[[length(rows) + 1L]] <<- M[keep, , drop = FALSE]
    rhs <<- c(rhs, b[keep])
  }
  I <- diag(n)
  A <- if (is.null(p$A)) matrix(0, 0, n) else p$A
  bl <- if (is.null(p$bl)) numeric() else p$bl
  bu <- if (is.null(p$bu)) numeric() else p$bu
  eq <- is.finite(bl) & bl == bu
  rows_eq <- A[eq, , drop = FALSE]
  b_eq <- bu[eq]
  add(A[!eq, , drop = FALSE], bu[!eq])
  add(-A[!eq, , drop = FALSE], -bl[!eq])
  add(I, p$upper)
  add(-I, -p$lower)
  Aall <- rbind(rows_eq, do.call(rbind, rows))
  res <- clarabel::clarabel(
    A = Aall,
    b = c(b_eq, rhs),
    q = p$f,
    P = methods::as(Matrix::Matrix(p$H, sparse = TRUE), "generalMatrix"),
    cones = list(z = nrow(rows_eq), l = length(rhs)),
    control = clarabel::clarabel_control(
      verbose = FALSE,
      tol_gap_abs = 1e-10,
      tol_gap_rel = 1e-10,
      tol_feas = 1e-10
    )
  )
  stopifnot(res$status == 2L) # Solved
  sum(p$f * res$x) + sum(res$x * (p$H %*% res$x)) / 2 + p$constant
}

errors <- vapply(
  problems,
  function(p) {
    abs(clarabel_value(p) - p$opt) / max(1, abs(p$opt))
  },
  0
)
print(signif(errors, 3))
stopifnot(all(errors <= 1e-6))

dir.create(fixtures, showWarnings = FALSE, recursive = TRUE)
for (nm in names(problems)) {
  p <- problems[[nm]]
  # Rows of A only when the problem has them; bounds always.
  p <- p[intersect(
    c(
      "name",
      "H",
      "f",
      "constant",
      "lower",
      "upper",
      "A",
      "bl",
      "bu",
      "opt",
      "readme_opt"
    ),
    names(p)
  )]
  problems[[nm]] <- p
}
problems <- problems[order(names(problems), method = "radix")]
out <- file.path(fixtures, "maros-meszaros.rds")
saveRDS(problems, out, version = 2, compress = "xz")

sha256 <- function(path) {
  tool <- if (nzchar(Sys.which("sha256sum"))) "sha256sum" else "shasum -a 256"
  strsplit(system(paste(tool, shQuote(path)), intern = TRUE), " ")[[1]][[1]]
}
prov <- c(
  "Maros-Meszaros, CRAN tier (design section 14, D21)",
  "",
  "Generated by tools/maros-meszaros/make-fixture; do not edit.",
  "",
  sprintf("  Fixture:   maros-meszaros.rds, %d problems", length(problems)),
  sprintf("  SHA-256:   %s", sha256(out)),
  sprintf("  SIF:       https://github.com/ralna/SIF at %s", args[[3]]),
  "             BSD-3-Clause, Copyright (C) 2000 Nick Gould, Dominique",
  "             Orban and Philippe Toint; the notice is in inst/COPYRIGHTS",
  sprintf("  SIFDecode: https://github.com/ralna/SIFDecode %s", args[[4]]),
  sprintf("  CUTEst:    https://github.com/ralna/CUTEst %s", args[[5]]),
  "  OPT:       00README.QP of the Maros-Meszaros set (October 1998), its",
  "             OPT column, as tools/maros-meszaros/opt.csv; 0 for HS268",
  "             and S268",
  "  QPTEST:    transcribed from the set's QPTEST file, the example of",
  "             section 2 of Maros and Meszaros (1999); not decoded",
  "",
  "Problems (name, SIF file, SIFDecode parameters, SHA-256 of the SIF file):",
  "",
  sprintf(
    "  %-9s %-8s %-6s %s",
    files$name,
    files$file,
    ifelse(nzchar(files$param), files$param, "-"),
    files$sha256
  )
)
writeLines(prov, file.path(fixtures, "maros-meszaros.PROVENANCE"))
cat(sprintf("wrote %s (%d bytes)\n", out, file.size(out)))
