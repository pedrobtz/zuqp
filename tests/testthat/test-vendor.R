# The vendored DAQP is what src/vendor/PROVENANCE says it is (design
# section 9, D19). tools/vendor-daqp writes PROVENANCE; tools/verify-vendor,
# in .github/workflows/vendor.yaml, also re-vendors from the release archive
# and compares. This is the part that runs on every R CMD check leg.

test_that("every vendored file has the SHA-256 PROVENANCE records, and no other file is there", {
  skip_if_not(
    exists("sha256sum", envir = asNamespace("tools")),
    "tools::sha256sum() needs R 4.5 or later"
  )
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  vendor <- file.path(dir, "src", "vendor")
  provenance <- read_provenance(file.path(vendor, "PROVENANCE"))

  files <- list.files(
    file.path(vendor, "daqp"),
    recursive = TRUE,
    all.files = TRUE
  )
  files <- sort(file.path("daqp", files[!build_product(files)]))
  # Both directions: nothing vendored is unrecorded, nothing recorded is
  # missing. 11 .c files, 13 headers and the licence (design section 9).
  expect_identical(files, sort(names(provenance$sha256)))
  expect_length(files, 25L)

  sha256sum <- get("sha256sum", envir = asNamespace("tools"))
  actual <- sha256sum(file.path(vendor, names(provenance$sha256)))
  names(actual) <- names(provenance$sha256)
  expect_identical(actual, provenance$sha256)
})

test_that("PROVENANCE pins the release D19 chose, with no patches", {
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  provenance <- read_provenance(file.path(dir, "src", "vendor", "PROVENANCE"))
  expect_identical(provenance$fields$Version, "v0.12.1")
  expect_match(provenance$fields$Commit, "^08b456a[0-9a-f]{33}$")
  expect_identical(provenance$patches, character())
})

test_that("the installed COPYRIGHTS carries DAQP's licence", {
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  licence <- readLines(
    file.path(dir, "src", "vendor", "daqp", "LICENSE"),
    encoding = "UTF-8"
  )
  copyrights <- readLines(
    system.file("COPYRIGHTS", package = "zuqp"),
    encoding = "UTF-8"
  )
  at <- match(licence[[1]], copyrights)
  expect_false(is.na(at))
  expect_identical(copyrights[at + seq_along(licence) - 1L], licence)
})

test_that("the sources are found wherever the suite is run from them", {
  # zuqp_source_dir() returning NULL skips the tests above; under R CMD
  # check and in the source tree it must not, or they skip on every leg.
  # R CMD check is told by the variable it sets, not by is_checking(),
  # which test_check() makes true under covr too, where only the installed
  # package (a DESCRIPTION, no src/) is above the tests.
  r_cmd_check <- nzchar(Sys.getenv("_R_CHECK_PACKAGE_NAME_"))
  in_source <- all(file.exists(test_path("..", "..", c("DESCRIPTION", "src"))))
  skip_if_not(
    r_cmd_check || in_source,
    "neither R CMD check nor the source tree: the installed tests"
  )
  expect_false(is.null(zuqp_source_dir()))
})

test_that("read_provenance() reads the header, the patch list and the sums", {
  path <- withr::local_tempfile()
  writeLines(
    c(
      "DAQP, vendored by tools/vendor-daqp. Do not edit: re-run that script.",
      "",
      "  Version:       v9.9.9",
      "  Commit:        abc123",
      "  Patches:       applied in this order, from tools/patches/",
      "                 0001-one.patch",
      "                 0002-two.patch",
      "",
      "Prose that mentions 0003-not-a-patch.patch.",
      "",
      "sha256:",
      "aa11  daqp/LICENSE",
      "bb22  daqp/src/api.c",
      ""
    ),
    path
  )
  p <- read_provenance(path)
  expect_identical(p$fields$Version, "v9.9.9")
  expect_identical(p$fields$Commit, "abc123")
  expect_identical(p$patches, c("0001-one.patch", "0002-two.patch"))
  expect_identical(
    p$sha256,
    c("daqp/LICENSE" = "aa11", "daqp/src/api.c" = "bb22")
  )

  writeLines(
    c(
      "  Version:       v1",
      "  Patches:       none",
      "",
      "sha256:",
      "cc  daqp/x"
    ),
    path
  )
  p <- read_provenance(path)
  expect_identical(p$patches, character())
  expect_identical(p$sha256, c("daqp/x" = "cc"))
})
