## Submission

This is a first submission.

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE
  New submission

## Notes for the reviewer

* Possibly misspelled words in DESCRIPTION, if flagged, are names: 'DAQP'
  is the bundled solver, Arnström is the first author of the cited
  paper, and 'quadprog' is the CRAN package whose interface
  qp_solve_quadprog() follows.

* The package bundles DAQP v0.12.1 (MIT), by Daniel Arnström and
  contributors, unmodified, under src/vendor/daqp/. Its authors are
  credited in Authors@R, and inst/COPYRIGHTS records its notice and
  license.

* The compiled code calls no stdio, abort(), exit() or the system random
  number generator, and the shared object exports only R_init_zuqp; the
  test suite checks both.

## Test environments

GitHub Actions (pedrobtz/r-actions): macOS (arm64), Windows and Ubuntu
R-release, Ubuntu R-oldrel-1 and Windows R-devel; the clang23,
ubuntu-clang and ubuntu-gcc16 R-devel containers; noSuggests and noLD;
ASan and UBSan (gcc and clang), valgrind, rchk, LTO, gcc -fanalyzer and
gctorture; CRAN's HTML validation (vnu) and the rlibro and rcnst checks;
the test suite in shuffled order.
