# The package's source tree and src/vendor/PROVENANCE, for test-vendor.R,
# test-info.R and test-symbols.R. Ported from zuprima's helper-vendor.R.
#
# devtools::test() and tools/ci-run-tests.R run in the source tree, so it is
# two levels up. R CMD check runs a copy of the tests in
# zuqp.Rcheck/tests/testthat and keeps the unpacked sources in
# zuqp.Rcheck/00_pkg_src/zuqp. NULL when neither exists, as when the tests
# of an installed package are run on their own.
zuqp_source_dir <- function() {
  candidates <- c(
    test_path("..", ".."),
    test_path("..", "..", "00_pkg_src", "zuqp")
  )
  for (dir in candidates) {
    if (file.exists(file.path(dir, "src", "vendor", "PROVENANCE"))) {
      return(normalizePath(dir))
    }
  }
  NULL
}

# src/vendor/PROVENANCE, which tools/vendor-daqp writes, as a list: the
# "  Key: value" fields of its header, the patches it lists (character(0)
# for "none"), and the SHA-256 of every vendored file, a named character
# vector from the lines after "sha256:", named by the path under
# src/vendor/.
read_provenance <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  at <- match("sha256:", lines)
  if (is.na(at)) {
    fail(paste("no sha256: line in", path))
  }
  head <- lines[seq_len(at - 1)]
  keyed <- grepl("^  [A-Za-z0-9-]+: ", head)
  fields <- sub("^  [^:]+: +", "", head[keyed])
  names(fields) <- sub("^  ([^:]+):.*$", "\\1", head[keyed])
  # The patch list is the "Patches:" line's continuation, one name a line.
  from <- which(startsWith(head, "  Patches:"))
  rest <- head[-seq_len(from)]
  rest <- rest[seq_len(match(TRUE, !grepl("^ +[^ ]+\\.patch$", rest)) - 1)]
  patches <- trimws(rest)
  sums <- lines[-seq_len(at)]
  sums <- sums[nzchar(sums)]
  hashes <- sub(" .*$", "", sums)
  names(hashes) <- sub("^[0-9a-f]+ +", "", sums)
  list(fields = as.list(fields), patches = patches, sha256 = hashes)
}

# Files a build leaves beside the vendored sources: objects, and the
# coverage tools' notes and counts.
build_product <- function(files) {
  grepl("\\.(o|obj|gcno|gcda|gcov|so|dll|dylib)$", files)
}
