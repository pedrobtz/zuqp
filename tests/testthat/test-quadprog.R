# qp_solve_quadprog() against quadprog::solve.QP() (roadmap Stage 3, design
# section 5, D5 and D16): the same arguments give the same list, field for
# field, within 1e-8 relative; it stops where solve.QP() stops; and every
# solution it returns passes the KKT conditions of quadprog's own problem,
# computed from the arguments alone (helper-quadprog.R). The deliberate
# differences design section 5 lists are tested as differences.

test_that("the result has solve.QP()'s names, types and lengths", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20261229)
  problems <- list(quadprog_example())
  for (i in 1:40) {
    n <- sample(2:12, 1)
    problems[[length(problems) + 1]] <- random_quadprog(
      n,
      sample(0:12, 1),
      n_eq = sample(0:min(2, n - 1), 1)
    )
  }
  # Nothing active, and no constraints at all.
  problems[[length(problems) + 1]] <- list(
    Dmat = diag(2),
    dvec = c(1, 1),
    Amat = diag(2),
    bvec = c(-5, -5),
    meq = 0
  )
  problems[[length(problems) + 1]] <- list(
    Dmat = diag(2),
    dvec = c(1, 1),
    Amat = matrix(0, 2, 0),
    bvec = numeric(0),
    meq = 0
  )
  same <- vapply(
    problems,
    function(qp) {
      identical(
        quadprog_shape(call_quadprog(qp_solve_quadprog, qp)),
        quadprog_shape(call_quadprog(quadprog::solve.QP, qp))
      )
    },
    logical(1)
  )
  expect_identical(which(!same), integer(0), label = "problems whose shape differs")
  # The comparison sees a difference: one field of another type.
  res <- call_quadprog(qp_solve_quadprog, problems[[1]])
  res$iact <- as.double(res$iact)
  expect_false(identical(
    quadprog_shape(res),
    quadprog_shape(call_quadprog(quadprog::solve.QP, problems[[1]]))
  ))
  # Names on the inputs reach neither solution: quadprog's are unnamed.
  qp <- quadprog_example()
  dimnames(qp$Dmat) <- list(c("a", "b", "c"), c("a", "b", "c"))
  names(qp$dvec) <- c("a", "b", "c")
  res <- call_quadprog(qp_solve_quadprog, qp)
  expect_identical(
    quadprog_shape(res),
    quadprog_shape(call_quadprog(quadprog::solve.QP, qp))
  )
  expect_null(names(res$solution))
  expect_null(names(res$unconstrained.solution))
})

test_that("solution, value, unconstrained.solution, Lagrangian and iact match solve.QP()", {
  # One row per problem, compared at the end: an expectation per field per
  # problem would cost the gctorture check minutes, and the largest error
  # over the problems is the same test.
  skip_if_not_installed("quadprog")
  withr::local_seed(20261230)
  rows <- lapply(1:150, function(i) {
    n <- sample(2:25, 1)
    r <- sample(0:30, 1)
    qp <- random_quadprog(n, r, n_eq = sample(0:min(3, r, n - 1), 1))
    res <- call_quadprog(qp_solve_quadprog, qp)
    sol <- call_quadprog(quadprog::solve.QP, qp)
    # Inequalities' multipliers as they are; the equalities' up to sign,
    # since quadprog's own sign for those is arbitrary (D16).
    ineq <- seq_along(sol$Lagrangian) > qp$meq
    k <- quadprog_kkt(qp, res)
    data.frame(
      solution = rel_err(res$solution, sol$solution),
      value = rel_err(res$value, sol$value),
      unconstrained = rel_err(
        res$unconstrained.solution,
        sol$unconstrained.solution
      ),
      lagrangian = rel_err(res$Lagrangian[ineq], sol$Lagrangian[ineq]),
      equality = rel_err(res$Lagrangian[!ineq], abs(sol$Lagrangian[!ineq])),
      # iact in ascending order, quadprog's in the order it added them.
      iact = identical(res$iact, sort(sol$iact)),
      iterations = identical(res$iterations[[2]], NA_integer_) &&
        res$iterations[[1]] >= 1L,
      active = sum(sol$iact > 0, na.rm = TRUE),
      stationarity = k$stationarity,
      infeasibility = k$infeasibility,
      complementarity = k$complementarity,
      sign = k$sign,
      kkt_equality = k$equality
    )
  })
  d <- do.call(rbind, rows)
  worst <- function(field) sprintf("%s (worst: problem %d)", field, which.max(abs(d[[field]])))
  for (field in c("solution", "value", "unconstrained", "lagrangian", "equality")) {
    expect_lte(max(d[[field]]), 1e-8, label = worst(field))
  }
  expect_identical(which(!d$iact), integer(0), label = "problems whose iact differs")
  expect_true(all(d$iterations))
  # The KKT conditions of quadprog's problem (helper-quadprog.R).
  for (field in c("stationarity", "complementarity", "kkt_equality")) {
    expect_lte(max(d[[field]]), 1e-8, label = worst(field))
  }
  expect_lte(max(d$infeasibility), 1e-6, label = worst("infeasibility"))
  expect_gte(min(d$sign), -1e-8, label = worst("sign"))
  # The problems reach the working set: most have active columns, and
  # some have equalities.
  expect_gt(sum(d$active), 300)
})

test_that("?solve.QP's example gives quadprog's answer", {
  skip_if_not_installed("quadprog")
  qp <- quadprog_example()
  res <- call_quadprog(qp_solve_quadprog, qp)
  sol <- call_quadprog(quadprog::solve.QP, qp)
  expect_lte(rel_err(res$solution, sol$solution), 1e-8)
  expect_lte(rel_err(res$value, sol$value), 1e-8)
  expect_identical(res$unconstrained.solution, c(0, 5, 0))
  expect_lte(rel_err(res$Lagrangian, sol$Lagrangian), 1e-8)
  # The help page's solution: the second and third columns active.
  expect_identical(sort(sol$iact), 2:3)
  expect_identical(res$iact, 2:3)
  expect_quadprog_kkt(qp, res)
  # And the solution by hand: x = (10, 22, 44) / 21, value -50 / 21.
  expect_lte(rel_err(res$solution, c(10, 22, 44) / 21), 1e-12)
  expect_lte(rel_err(res$value, -50 / 21), 1e-12)
})

test_that("iact is 0L when no constraint is active, and NA without constraints, as in solve.QP()", {
  skip_if_not_installed("quadprog")
  qp <- list(
    Dmat = diag(2),
    dvec = c(1, 1),
    Amat = diag(2),
    bvec = c(-5, -5),
    meq = 0
  )
  res <- call_quadprog(qp_solve_quadprog, qp)
  expect_identical(res$iact, 0L)
  expect_identical(call_quadprog(quadprog::solve.QP, qp)$iact, 0L)
  expect_identical(res$Lagrangian, c(0, 0))
  expect_identical(res$solution, c(1, 1))
  # With no columns, quadprog's iact[1:0] of a zero-length vector is NA.
  qp$Amat <- matrix(0, 2, 0)
  qp$bvec <- numeric(0)
  res <- call_quadprog(qp_solve_quadprog, qp)
  sol <- call_quadprog(quadprog::solve.QP, qp)
  expect_identical(sol$iact, NA_integer_)
  expect_identical(res$iact, NA_integer_)
  expect_identical(res$Lagrangian, numeric(0))
  expect_identical(res$solution, c(1, 1))
  # bvec may be left out, or NULL, when Amat has no columns.
  expect_identical(qp_solve_quadprog(diag(2), c(1, 1), qp$Amat), res)
  expect_identical(qp_solve_quadprog(diag(2), c(1, 1), qp$Amat, NULL), res)
})

test_that("unconstrained.solution is NA for a Dmat that is singular to rounding", {
  # zuqp#64: cov() of three columns, the third the sum of the others, is
  # rank 2 of 3, and chol() factors it with a pivot of rounding, which gave
  # unconstrained.solution entries near 5.6e14. quadprog itself refuses
  # such a Dmat ("matrix D in quadratic function is not positive
  # definite!"), so it has no answer to compare with; the answer is NA.
  # Then 50 random rank-2 3 x 3 Dmat, and a positive definite one, whose
  # unconstrained solution is solve(D, d).
  X <- cbind(a = c(1, 2, 4, 7), b = c(2, 1, 0, 5))
  X <- cbind(X, c = X[, 1] + X[, 2])
  na_of <- function(D) {
    all(is.na(
      qp_solve_quadprog(
        D,
        c(1, 1, 1),
        cbind(diag(3), -diag(3)),
        rep(-1, 6)
      )$unconstrained.solution
    ))
  }
  withr::local_seed(64)
  random <- vapply(
    1:50,
    function(k) {
      B <- matrix(stats::rnorm(6), 3, 2)
      na_of(B %*% t(B))
    },
    TRUE
  )
  D <- matrix(c(2, 1, 0, 1, 2, 1, 0, 1, 2), 3)
  pd <- qp_solve_quadprog(D, c(1, 2, 3), cbind(diag(3), -diag(3)), rep(-9, 6))
  # The threshold: D = diag(1, t), whose smallest pivot squared is t, at
  # 1e-12 and a part in a million either side.
  at <- function(t) na_of(diag(c(1, t, 1)))
  # chol()'s refusal of an exact zero pivot is NA in any language.
  withr::local_language("ru")
  ru <- na_of(diag(c(1, 0, 1)))
  expect_identical(
    list(
      cov = na_of(stats::cov(X)),
      random = sum(random),
      pd = isTRUE(all.equal(pd$unconstrained.solution, solve(D, c(1, 2, 3)))),
      below = at(1e-12 * (1 - 1e-6)),
      above = at(1e-12 * (1 + 1e-6)),
      ru = ru
    ),
    list(
      cov = TRUE,
      random = 50L,
      pd = TRUE,
      below = TRUE,
      above = FALSE,
      ru = TRUE
    )
  )
})

test_that("zuqp_infeasible is raised exactly where solve.QP() stops on inconsistent constraints", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20261231)
  rows <- lapply(1:120, function(i) {
    n <- sample(2:12, 1)
    r <- sample(0:12, 1)
    qp <- random_quadprog(n, r, n_eq = sample(0:min(2, r, n - 1), 1))
    kind <- i %% 3
    if (kind > 0) {
      qp <- make_infeasible(qp, equality = kind == 2)
    }
    zu <- stop_of(call_quadprog(qp_solve_quadprog, qp))
    ref <- stop_of(call_quadprog(quadprog::solve.QP, qp))
    data.frame(
      kind = kind,
      zu = if (is.null(zu)) "none" else paste(class(zu), collapse = " "),
      ref = if (is.null(ref)) "none" else conditionMessage(ref)
    )
  })
  d <- do.call(rbind, rows)
  # Both kinds of contradiction stop both, and nothing else stops either.
  expect_identical(d$ref[d$kind == 0], rep("none", 40))
  expect_identical(d$zu[d$kind == 0], rep("none", 40))
  expect_identical(
    d$ref[d$kind > 0],
    rep("constraints are inconsistent, no solution!", 80)
  )
  expect_identical(
    d$zu[d$kind > 0],
    rep("zuqp_infeasible zuqp_error error condition", 80)
  )
  # 0'x >= 1, which DAQP's setup finds: a zero column, as an inequality and
  # as an equality.
  for (meq in 0:1) {
    args <- list(diag(2), c(1, 1), cbind(0, diag(2)), c(1, 0, 0), meq)
    expect_error(do.call(quadprog::solve.QP, args), "inconsistent")
    expect_error(do.call(qp_solve_quadprog, args), class = "zuqp_infeasible")
  }
  # The condition names the function and says why.
  cnd <- stop_of(qp_solve_quadprog(diag(1), 1, cbind(1, -1), c(1, 0)))
  expect_identical(cnd$call[[1]], quote(qp_solve_quadprog))
  expect_match(conditionMessage(cnd), "inconsistent")
})

test_that("meq takes 0 to q, and q + 1 is refused as solve.QP() refuses it", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20270101)
  # q equalities: Amat's three columns through x0, with n = 5.
  x0 <- stats::rnorm(5)
  Amat <- matrix(stats::rnorm(15), 5)
  qp <- list(
    Dmat = crossprod(matrix(stats::rnorm(25), 5)) + diag(5),
    dvec = stats::rnorm(5),
    Amat = Amat,
    bvec = as.vector(crossprod(Amat, x0)) - c(0, 0.5, 0.5)
  )
  for (meq in 0:3) {
    qp$meq <- meq
    res <- call_quadprog(qp_solve_quadprog, qp)
    sol <- call_quadprog(quadprog::solve.QP, qp)
    expect_lte(rel_err(res$solution, sol$solution), 1e-8, label = meq)
    expect_lte(rel_err(res$value, sol$value), 1e-8, label = meq)
    # Every equality is active.
    expect_true(all(seq_len(meq) %in% res$iact), label = meq)
    expect_quadprog_kkt(qp, res, label = meq)
  }
  # A whole double and an integer are the same meq.
  qp$meq <- 2
  res <- call_quadprog(qp_solve_quadprog, qp)
  qp$meq <- 2L
  expect_identical(call_quadprog(qp_solve_quadprog, qp), res)
  # q + 1 and -1: solve.QP() stops, zuqp refuses.
  for (meq in c(-1, 4)) {
    qp$meq <- meq
    expect_error(call_quadprog(quadprog::solve.QP, qp), "meq is invalid")
    expect_error(
      call_quadprog(qp_solve_quadprog, qp),
      class = "zuqp_invalid_argument",
      label = meq
    )
  }
  # Not a single whole number from 0 to q.
  for (meq in list(NA, NA_real_, Inf, -Inf, 2^31, "1", c(1, 1), NULL)) {
    qp$meq <- meq
    expect_error(
      call_quadprog(qp_solve_quadprog, qp),
      "`meq` must be",
      class = "zuqp_invalid_argument",
      label = deparse(meq)
    )
  }
})

test_that("inputs solve.QP() accepts give solve.QP()'s answer", {
  skip_if_not_installed("quadprog")
  skip_if_not_installed("Matrix")
  withr::local_seed(20270102)
  qp <- random_quadprog(6, 5, n_eq = 1)
  base <- call_quadprog(qp_solve_quadprog, qp)
  expect_lte(
    rel_err(base$solution, call_quadprog(quadprog::solve.QP, qp)$solution),
    1e-8
  )
  same <- function(changed, label) {
    expect_identical(call_quadprog(qp_solve_quadprog, changed), base,
      label = label
    )
    expect_lte(
      rel_err(
        call_quadprog(quadprog::solve.QP, changed)$solution,
        base$solution
      ),
      1e-8,
      label = label
    )
  }
  # A Matrix Dmat and a sparse Matrix Amat.
  changed <- qp
  changed$Dmat <- Matrix::Matrix(qp$Dmat)
  same(changed, "Matrix Dmat")
  changed <- qp
  changed$Amat <- Matrix::Matrix(qp$Amat, sparse = TRUE)
  same(changed, "sparse Amat")
  # dvec and bvec as one-column matrices, as D %*% x gives.
  changed <- qp
  changed$dvec <- matrix(qp$dvec)
  changed$bvec <- matrix(qp$bvec, nrow = 1)
  same(changed, "matrix dvec and bvec")
  # Dimnames and names, which neither solution keeps.
  changed <- qp
  dimnames(changed$Dmat) <- list(letters[1:6], letters[1:6])
  dimnames(changed$Amat) <- list(letters[1:6], NULL)
  names(changed$dvec) <- letters[1:6]
  names(changed$bvec) <- paste0("c", seq_along(qp$bvec))
  same(changed, "names")

  # Integer data: the same problem as its doubles.
  int <- list(
    Dmat = matrix(c(4L, 1L, 1L, 3L), 2),
    dvec = c(1L, 2L),
    Amat = matrix(c(1L, 1L, -1L, 0L), 2),
    bvec = c(1L, -2L),
    meq = 1L
  )
  dbl <- lapply(int, function(v) {
    storage.mode(v) <- "double"
    v
  })
  expect_identical(
    call_quadprog(qp_solve_quadprog, int),
    call_quadprog(qp_solve_quadprog, dbl)
  )
  expect_lte(
    rel_err(
      call_quadprog(qp_solve_quadprog, int)$solution,
      call_quadprog(quadprog::solve.QP, int)$solution
    ),
    1e-8
  )

  # nearPD()'s result, as solve.QP() takes it (D22).
  near <- Matrix::nearPD(matrix(c(1, 0.9, 0.7, 0.9, 1, 0.9, 0.7, 0.9, 1), 3))
  args <- list(near$mat, c(1, 2, 3), diag(3), c(0, 0, 0))
  res <- do.call(qp_solve_quadprog, args)
  sol <- do.call(quadprog::solve.QP, args)
  expect_lte(rel_err(res$solution, sol$solution), 1e-8)
  expect_lte(rel_err(res$value, sol$value), 1e-8)
  expect_lte(
    rel_err(res$unconstrained.solution, sol$unconstrained.solution),
    1e-8
  )

  # bvec left out is zeros, as in solve.QP().
  args <- list(diag(2), c(-1, 3), diag(2))
  res <- do.call(qp_solve_quadprog, args)
  expect_identical(res, qp_solve_quadprog(diag(2), c(-1, 3), diag(2), c(0, 0)))
  expect_identical(res$solution, c(0, 3))
  expect_lte(
    rel_err(res$solution, do.call(quadprog::solve.QP, args)$solution),
    1e-8
  )
})

test_that("the arguments solve.QP() refuses are zuqp_invalid_argument, naming the argument", {
  skip_if_not_installed("quadprog")
  ok <- list(
    Dmat = diag(2),
    dvec = c(1, 1),
    Amat = diag(2),
    bvec = c(0, 0),
    meq = 0
  )
  with_arg <- function(name, value) {
    args <- ok
    args[name] <- list(value)
    args
  }
  cases <- list(
    list("Dmat", matrix(1, 2, 3), "`Dmat` must be square"),
    list("Dmat", NULL, "`Dmat` must be a numeric matrix"),
    list("Dmat", c(1, 0, 0, 1), "`Dmat` must be a numeric matrix"),
    list("Dmat", matrix(c(1, NA, NA, 1), 2), "`Dmat` must be finite"),
    list("Dmat", matrix(c(1, 0, 0, Inf), 2), "`Dmat` must be finite"),
    list("dvec", c(1, 1, 1), "`dvec` must have length 2"),
    list("dvec", c(1, NA), "`dvec` must be finite"),
    list("dvec", c(1, Inf), "`dvec` must be finite"),
    list("Amat", diag(3), "`Amat` must have 2 rows"),
    list("Amat", c(1, 1), "`Amat` must be a numeric matrix"),
    list("Amat", matrix(c(1, NA, 0, 1), 2), "`Amat` must be finite"),
    list("bvec", 0, "`bvec` must have length 2"),
    list("bvec", c(0, 0, 0), "`bvec` must have length 2"),
    list("bvec", c(0, NA), "`bvec` has NA or NaN"),
    list("bvec", c(0, NaN), "`bvec` has NA or NaN"),
    list("bvec", c(0, Inf), "`bvec` cannot be Inf")
  )
  # A data frame for either matrix.
  for (name in c("Dmat", "Amat")) {
    cases[[length(cases) + 1]] <- list(
      name,
      as.data.frame(ok[[name]]),
      sprintf("`%s` must be a matrix, not a data frame", name)
    )
  }
  # Each case's outcome, compared at the end (an expectation each would
  # cost the gctorture check more than the solves do).
  outcome <- vapply(
    cases,
    function(case) {
      args <- with_arg(case[[1]], case[[2]])
      ref <- stop_of(do.call(quadprog::solve.QP, args))
      zu <- stop_of(do.call(qp_solve_quadprog, args))
      if (is.null(ref)) {
        return("solve.QP() took it")
      }
      if (!inherits(zu, "zuqp_invalid_argument")) {
        return("not a zuqp_invalid_argument")
      }
      if (!grepl(case[[3]], conditionMessage(zu), fixed = TRUE)) {
        return(conditionMessage(zu))
      }
      "refused by both"
    },
    ""
  )
  names(outcome) <- vapply(
    cases,
    function(case) paste(case[[1]], deparse(case[[2]])[[1]]),
    ""
  )
  expect_identical(
    outcome[outcome != "refused by both"],
    stats::setNames(character(0), character(0))
  )
  expect_length(outcome, 18)
  # Amat left out.
  expect_error(quadprog::solve.QP(diag(2), c(1, 1)))
  expect_error(
    qp_solve_quadprog(diag(2), c(1, 1)),
    "`Amat` is missing",
    class = "zuqp_invalid_argument"
  )
  # An equality at -Inf, which no point meets.
  expect_error(
    qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(-Inf, 0), meq = 1),
    "`bvec` cannot be -Inf",
    class = "zuqp_invalid_argument"
  )
  # The condition's call is the user's.
  cnd <- stop_of(qp_solve_quadprog(diag(2), c(1, 1, 1), diag(2)))
  expect_identical(cnd$call[[1]], quote(qp_solve_quadprog))
})

test_that("the differences from solve.QP() that design section 5 lists hold", {
  skip_if_not_installed("quadprog")
  # Dmat is checked for symmetry (design section 8), where solve.QP() reads
  # its upper triangle only.
  asym <- matrix(c(2, 0, 1, 2), 2)
  expect_identical(
    quadprog::solve.QP(asym, c(1, 1), diag(2), c(0, 0))$solution,
    quadprog::solve.QP(matrix(c(2, 1, 1, 2), 2), c(1, 1), diag(2), c(0, 0))$solution
  )
  expect_error(
    qp_solve_quadprog(asym, c(1, 1), diag(2), c(0, 0)),
    "`Dmat` must be symmetric",
    class = "zuqp_invalid_argument"
  )
  # A logical matrix is refused (D22); solve.QP() takes it as 0 and 1.
  expect_no_error(quadprog::solve.QP(diag(2) > 0, c(1, 1), diag(2), c(0, 0)))
  expect_error(
    qp_solve_quadprog(diag(2) > 0, c(1, 1), diag(2), c(0, 0)),
    "`Dmat` must be numeric",
    class = "zuqp_invalid_argument"
  )
  # A fractional or logical meq is refused; solve.QP() truncates it.
  for (meq in list(0.5, TRUE)) {
    expect_no_error(quadprog::solve.QP(diag(2), c(1, 1), diag(2), c(0, 0), meq))
    expect_error(
      qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(0, 0), meq),
      "`meq` must be",
      class = "zuqp_invalid_argument"
    )
  }
  # An inequality at -Inf bounds nothing; solve.QP() refuses the Inf.
  expect_error(quadprog::solve.QP(diag(2), c(1, 1), diag(2), c(-Inf, 0)))
  res <- qp_solve_quadprog(diag(2), c(1, -1), diag(2), c(-Inf, 0))
  expect_identical(res$solution, c(1, 0))
  expect_identical(res$iact, 2L)
  expect_identical(
    res[c("solution", "value")],
    qp_solve_quadprog(diag(2), c(1, -1), diag(2)[, 2, drop = FALSE], 0)[
      c("solution", "value")
    ]
  )
  # Character data is refused; solve.QP() converts it with as.double().
  expect_no_error(quadprog::solve.QP(diag(2), c("1", "1"), diag(2), c(0, 0)))
  expect_error(
    qp_solve_quadprog(diag(2), c("1", "1"), diag(2), c(0, 0)),
    "`dvec` must be a numeric vector",
    class = "zuqp_invalid_argument"
  )
  # And so is a factor, which solve.QP() takes as its codes.
  expect_no_error(quadprog::solve.QP(diag(2), c(1, 1), diag(2), factor(c(0, 0))))
  expect_error(
    qp_solve_quadprog(diag(2), c(1, 1), diag(2), factor(c(0, 0))),
    "`bvec` must be a numeric vector",
    class = "zuqp_invalid_argument"
  )
  # A Dmat that is not positive definite: solve.QP() stops on each. zuqp
  # stops with a zuqp_setup_error when it is indefinite (design section 8)
  # ...
  for (D in list(diag(c(1, -1)), diag(c(1, 0)))) {
    expect_error(
      quadprog::solve.QP(D, c(1, 1), diag(2), c(0, 0)),
      "not positive definite"
    )
  }
  expect_error(
    qp_solve_quadprog(diag(c(1, -1)), c(1, 1), diag(2), c(0, 0)),
    "nonconvex",
    class = "zuqp_setup_error"
  )
  # ... and solves a semidefinite problem with a solution, which has no
  # unique unconstrained solution: that field is NA.
  D <- diag(c(1, 0))
  res <- qp_solve_quadprog(D, c(1, -1), diag(2), c(0, 0))
  expect_lte(rel_err(res$solution, c(1, 0)), 1e-6)
  expect_identical(res$unconstrained.solution, c(NA_real_, NA_real_))
  qp <- list(Dmat = D, dvec = c(1, -1), Amat = diag(2), bvec = c(0, 0), meq = 0)
  expect_quadprog_kkt(qp, res, tol = 1e-6)
  # With no solution, it stops with a plain zuqp_error naming the status.
  cnd <- stop_of(qp_solve_quadprog(D, c(1, 1), diag(2), c(0, 0)))
  expect_identical(class(cnd), c("zuqp_error", "error", "condition"))
  expect_match(conditionMessage(cnd), "unbounded", fixed = TRUE)
})

# factorized = TRUE (design section 5, decided 2026-12-27): Dmat holds
# J = R^-1, where D = R'R, of which solve.QP() reads the upper triangle and
# the diagonal only. The oracle is solve.QP(J, ..., factorized = TRUE).

test_that("factorized = TRUE matches solve.QP(J, factorized = TRUE)", {
  # One row per problem, compared at the end, so the loop stays cheap under
  # gctorture.
  skip_if_not_installed("quadprog")
  withr::local_seed(20261227)
  rows <- lapply(1:40, function(i) {
    n <- sample(2:12, 1)
    r <- sample(0:12, 1)
    qp <- random_quadprog(n, r, n_eq = sample(0:min(2, r, n - 1), 1))
    qp$Dmat <- backsolve(chol(qp$Dmat), diag(n))
    res <- qp_solve_quadprog(
      qp$Dmat, qp$dvec, qp$Amat, qp$bvec, qp$meq,
      factorized = TRUE
    )
    sol <- quadprog::solve.QP(
      qp$Dmat, qp$dvec, qp$Amat, qp$bvec, qp$meq,
      factorized = TRUE
    )
    ineq <- seq_along(sol$Lagrangian) > qp$meq
    data.frame(
      solution = rel_err(res$solution, sol$solution),
      value = rel_err(res$value, sol$value),
      unconstrained = rel_err(
        res$unconstrained.solution,
        sol$unconstrained.solution
      ),
      lagrangian = rel_err(res$Lagrangian[ineq], sol$Lagrangian[ineq]),
      equality = rel_err(res$Lagrangian[!ineq], abs(sol$Lagrangian[!ineq])),
      iact = identical(res$iact, sort(sol$iact)),
      active = sum(sol$iact > 0, na.rm = TRUE)
    )
  })
  d <- do.call(rbind, rows)
  worst <- function(field) sprintf("%s (worst: problem %d)", field, which.max(d[[field]]))
  for (field in c("solution", "value", "unconstrained", "lagrangian", "equality")) {
    expect_lte(max(d[[field]]), 1e-8, label = worst(field))
  }
  expect_identical(which(!d$iact), integer(0), label = "problems whose iact differs")
  # The problems reach the working set.
  expect_gt(sum(d$active), 60)
})

test_that("factorized = TRUE reads Dmat's upper triangle only, as solve.QP() does", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20261228)
  qp <- random_quadprog(7, 8, n_eq = 1)
  D <- qp$Dmat
  J <- backsolve(chol(D), diag(7))
  solve_j <- function(fun, J) {
    fun(J, qp$dvec, qp$Amat, qp$bvec, qp$meq, factorized = TRUE)
  }
  # Garbage below the diagonal changes nothing: the result is the zeroed
  # J's, to the bit, and quadprog's.
  garbage <- J
  garbage[lower.tri(garbage)] <- stats::rnorm(21, sd = 10)
  res <- solve_j(qp_solve_quadprog, garbage)
  expect_identical(res, solve_j(qp_solve_quadprog, J))
  sol <- solve_j(quadprog::solve.QP, garbage)
  expect_lte(rel_err(res$solution, sol$solution), 1e-8)
  expect_lte(rel_err(res$unconstrained.solution, sol$unconstrained.solution), 1e-8)
  # So a full J Q, with Q orthogonal and (J Q)(J Q)' = D^-1, is read as its
  # upper triangle: solve.QP()'s answer, not D's.
  Q <- qr.Q(qr(matrix(stats::rnorm(49), 7)))
  JQ <- J %*% Q
  res <- solve_j(qp_solve_quadprog, JQ)
  sol <- solve_j(quadprog::solve.QP, JQ)
  expect_lte(rel_err(res$solution, sol$solution), 1e-8)
  expect_lte(rel_err(res$value, sol$value), 1e-8)
  expect_lte(rel_err(res$unconstrained.solution, sol$unconstrained.solution), 1e-8)
  of_d <- call_quadprog(quadprog::solve.QP, qp)
  expect_gt(rel_err(res$solution, of_d$solution), 1e-3)
})

test_that("factorized = TRUE takes a J with negative diagonal entries, and the identity as D", {
  skip_if_not_installed("quadprog")
  withr::local_seed(20261229)
  qp <- random_quadprog(6, 7, n_eq = 1)
  J <- backsolve(chol(qp$Dmat), diag(6))
  solve_j <- function(J, factorized = TRUE) {
    qp_solve_quadprog(J, qp$dvec, qp$Amat, qp$bvec, qp$meq, factorized = factorized)
  }
  # J S, with S a diagonal of signs, factors the same D: R^-1 is defined up
  # to the signs of its columns.
  signs <- c(-1, 1, -1, -1, 1, -1)
  expect_identical(solve_j(J %*% diag(signs)), solve_j(J))
  # The identity is its own factor: factorized changes nothing.
  expect_identical(solve_j(diag(6)), solve_j(diag(6), factorized = FALSE))
  ex <- quadprog_example()
  expect_identical(
    qp_solve_quadprog(ex$Dmat, ex$dvec, ex$Amat, ex$bvec, factorized = TRUE),
    qp_solve_quadprog(ex$Dmat, ex$dvec, ex$Amat, ex$bvec, factorized = FALSE)
  )
})

test_that("factorized must be TRUE or FALSE, and J's diagonal nonzero and finite", {
  # solve.QP() takes as.integer(factorized); zuqp refuses all but a flag.
  for (value in list(NA, 1, "TRUE", c(TRUE, TRUE))) {
    expect_error(
      qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(0, 0), factorized = value),
      "`factorized` must be TRUE or FALSE",
      class = "zuqp_invalid_argument"
    )
  }
  expect_error(
    qp_solve_quadprog(
      matrix(c(1, 0, 1, 0), 2), c(1, 1), diag(2), c(0, 0),
      factorized = TRUE
    ),
    "diagonal",
    class = "zuqp_invalid_argument"
  )
  expect_error(
    qp_solve_quadprog(diag(c(1, Inf)), c(1, 1), diag(2), c(0, 0), factorized = TRUE),
    "finite",
    class = "zuqp_invalid_argument"
  )
})

test_that("every status but success and infeasible is a zuqp_error naming it", {
  # Each of DAQP's exit flags, made up through the test-only C entry point
  # (helper-daqp.R), so the statuses no real problem reaches are covered.
  p <- qp_problem(diag(2), c(-1, -1), A = diag(2), bl = c(0, 0))
  statuses <- design_statuses()
  for (i in seq_len(nrow(statuses))) {
    code <- statuses$code[[i]]
    made <- made_up_result(p, code, x = c(1, 1))
    local_mocked_bindings(
      zqp_call_solve = function(problem, settings, raw = FALSE) made
    )
    cnd <- stop_of(qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(0, 0)))
    label <- statuses$status[[i]]
    if (isTRUE(made$success)) {
      expect_null(cnd, label = label)
    } else if (identical(made$status, "infeasible")) {
      expect_s3_class(cnd, "zuqp_infeasible")
    } else {
      expect_identical(
        class(cnd),
        c("zuqp_error", "error", "condition"),
        label = label
      )
      expect_match(
        conditionMessage(cnd),
        sprintf("%s (DAQP exit flag %d)", made$status, code),
        fixed = TRUE,
        label = label
      )
    }
  }
})

test_that("a hostile session solves the same problem the same", {
  withr::local_seed(8)
  qp <- random_quadprog(8, 5, n_eq = 2)
  before <- call_quadprog(qp_solve_quadprog, qp)
  msg <- conditionMessage(stop_of(
    qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(0, 0), meq = 2.5)
  ))
  withr::local_locale(c(LC_COLLATE = "C", LC_CTYPE = "C"))
  withr::local_options(OutDec = ",", scipen = -5, digits = 3)
  expect_identical(call_quadprog(qp_solve_quadprog, qp), before)
  expect_identical(
    conditionMessage(stop_of(
      qp_solve_quadprog(diag(2), c(1, 1), diag(2), c(0, 0), meq = 2.5)
    )),
    msg
  )
  expect_match(msg, "2.5", fixed = TRUE)
})
