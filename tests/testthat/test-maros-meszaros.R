# The CRAN tier of the Maros-Meszaros set (design section 14, D21; roadmap
# Stage 6): 26 problems of CUTE origin, decoded from their SIF files in
# ralna/SIF, and QPTEST. The oracle is 00README.QP's OPT column, to 1e-6 *
# max(1, |OPT|), with HS268 and S268 against 0 (the README lists 5.7e-7,
# where the optimum is 0), and the scaled KKT residuals of every solution,
# computed with none of zuqp's code. The CI tier, 72 dense problems, is
# tools/maros-meszaros/ci-tier.R, run by maros-meszaros.yaml. The loop
# collects what differs and asserts once; under gctorture it solves a floor
# of seven problems (helper-maros-meszaros.R).

test_that("the CRAN tier reaches 00README.QP's objectives", {
  bad <- character()
  for (p in mm_cases(mm_problems())) {
    res <- qp_solve(
      p$H,
      p$f,
      A = p$A,
      bl = p$bl,
      bu = p$bu,
      lower = p$lower,
      upper = p$upper
    )
    d <- mm_diff(p, res)
    if (length(d)) bad <- c(bad, sprintf("%s: %s", p$name, toString(d)))
  }
  expect_identical(bad, character())
})

test_that("the CRAN tier is the 27 problems D21 names, with their references", {
  problems <- mm_problems()
  cute <- c(
    "CVXQP1_S",
    "CVXQP2_S",
    "CVXQP3_S",
    "DUAL1",
    "DUAL2",
    "DUAL3",
    "DUAL4",
    "DUALC1",
    "DUALC2",
    "DUALC5",
    "DUALC8",
    "GENHS28",
    "HS118",
    "HS21",
    "HS268",
    "HS35",
    "HS35MOD",
    "HS51",
    "HS52",
    "HS53",
    "HS76",
    "LOTSCHD",
    "QPCBLEND",
    "S268",
    "TAME",
    "ZECEVIC2"
  )
  # In C's collation, so that no locale reorders them.
  expect_identical(
    sort(names(problems), method = "radix"),
    sort(c(cute, "QPTEST"), method = "radix")
  )
  expect_identical(
    unname(vapply(problems, `[[`, "", "name")),
    names(problems)
  )
  # The reference is the README's OPT, read as a number, but 0 for HS268
  # and S268.
  opt <- vapply(problems, `[[`, 0, "opt")
  readme <- as.numeric(vapply(problems, `[[`, "", "readme_opt"))
  zero <- names(problems) %in% c("HS268", "S268")
  expect_identical(unname(opt[!zero]), readme[!zero])
  expect_identical(unname(opt[zero]), c(0, 0))
  expect_identical(unname(readme[zero]), c(5.7310705e-07, 5.7310705e-07))
  # The floor gctorture runs is part of the set.
  expect_true(all(mm_floor %in% names(problems)))
})

test_that("the gctorture floor is the whole set outside gctorture", {
  problems <- list(a = 1, HS21 = 2)
  expect_identical(mm_cases(problems, torture = FALSE), problems)
  floor <- mm_cases(mm_problems(), torture = TRUE)
  expect_identical(names(floor), mm_floor)
})
