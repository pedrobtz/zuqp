# zuqp_info() (design sections 3 and 5): the DAQP facts come from
# R/daqp-version.R, which tools/vendor-daqp writes from what
# src/vendor/PROVENANCE records.

test_that("the DAQP fields are what PROVENANCE records", {
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  provenance <- read_provenance(file.path(dir, "src", "vendor", "PROVENANCE"))
  info <- zuqp_info()
  expect_identical(info$daqp_release, provenance$fields$Version)
  expect_identical(info$daqp_commit, provenance$fields$Commit)
  expect_identical(info$patches, provenance$patches)
  expect_match(info$daqp_commit, "^[0-9a-f]{40}$")
})

test_that("the list has its fixed fields, and version is the package's", {
  info <- zuqp_info()
  expect_identical(
    names(info),
    c("version", "daqp_release", "daqp_commit", "patches")
  )
  expect_identical(info$version, as.character(utils::packageVersion("zuqp")))
  expect_type(info$daqp_release, "character")
  expect_length(info$daqp_release, 1L)
  expect_type(info$daqp_commit, "character")
  expect_length(info$daqp_commit, 1L)
  expect_type(info$patches, "character")
  expect_false(is.object(info))
})
