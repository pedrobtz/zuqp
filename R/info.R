#' What zuqp is built from
#'
#' Reports zuqp's version and the release of DAQP it bundles, for bug
#' reports and for checking that two machines solve with the same solver.
#'
#' zuqp compiles a copy of DAQP's C sources, unchanged unless `patches`
#' lists a local patch. The package's `src/vendor/PROVENANCE` records the
#' same release and commit, with the checksum of every bundled file.
#'
#' @return A list with four fields:
#'
#' * `version`: zuqp's version, a string.
#' * `daqp_release`: the DAQP release bundled, a string such as `"v0.12.1"`.
#' * `daqp_commit`: the full commit hash of that release, a string.
#' * `patches`: the names of the local patches applied to DAQP, a character
#'   vector, empty when there are none.
#'
#' @export
#' @examples
#' zuqp_info()
zuqp_info <- function() {
  list(
    version = unname(getNamespaceVersion("zuqp")),
    daqp_release = zqp_daqp_version$release,
    daqp_commit = zqp_daqp_version$commit,
    patches = zqp_daqp_version$patches
  )
}
