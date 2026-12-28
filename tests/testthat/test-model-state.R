# A model's state after every sequence of calls (design section 7, D19 and
# D22, roadmap Stage 4): each sequence ends in the state the design
# documents, which is the cold solve of the problem the model holds, or a
# documented refusal that leaves the model as it was. Then the guards of
# the shared correctness rules: unwind, fork and owner.

test_that("a solve after an infeasible one reports the updated problem", {
  p <- seq_problem()
  m <- model_of(p)
  steps <- list(
    list(),
    # x1 + x2 >= 4.5 on [0, 2]^2: infeasible, found by the solve.
    list(bl = 4.5, bu = 6),
    list(bl = -1, bu = 1),
    list(f = c(-3, 1))
  )
  diffs <- character()
  statuses <- character()
  for (j in seq_along(steps)) {
    if (length(steps[[j]])) {
      update_with(m, steps[[j]])
    }
    p <- updated(p, steps[[j]])
    warm <- qp_solve_model(m)
    statuses <- c(statuses, warm$status)
    d <- warm_cold_diff(p, warm, cold_of(p))
    diffs <- c(diffs, if (length(d)) paste(j, d))
  }
  expect_identical(diffs, character())
  expect_identical(statuses, c("optimal", "infeasible", "optimal", "optimal"))
})

test_that("an update DAQP refuses is redone, so the next solve reports it (D19)", {
  p <- seq_problem()
  m <- model_of(p)
  expect_identical(qp_solve_model(m)$status, "optimal")
  # A zero row whose sides exclude 0 (0 x >= 1): daqp_update_ldp() refuses
  # it with -1. qp_update() is silent, as infeasibility is a status, and the
  # solve reports the problem the model now holds, not the previous one.
  steps <- list(
    list(A = matrix(0, 1, 2), bl = 1, bu = 3),
    # A later update of another part keeps the refused one pending.
    list(f = c(-2, -2)),
    # And an update DAQP accepts clears it.
    list(A = matrix(1, 1, 2)),
    list(bl = -1, bu = 1)
  )
  diffs <- character()
  statuses <- character()
  for (j in seq_along(steps)) {
    expect_no_error(update_with(m, steps[[j]]))
    p <- updated(p, steps[[j]])
    warm <- qp_solve_model(m)
    statuses <- c(statuses, warm$status)
    d <- warm_cold_diff(p, warm, cold_of(p))
    diffs <- c(diffs, if (length(d)) paste(j, d))
  }
  expect_identical(diffs, character())
  expect_identical(
    statuses,
    c("infeasible", "infeasible", "optimal", "optimal")
  )
})

test_that("an update DAQP refuses with another flag is a zuqp_setup_error", {
  # With eps_prox = 0 a singular H is DAQP's NONCONVEX. qp_solve() raises
  # zuqp_setup_error for it (design section 8), and so does qp_update(), after
  # the model takes the update: every solve then reports nonconvex, until an
  # update DAQP accepts.
  s <- qp_settings(eps_prox = 0)
  p <- seq_problem()
  m <- model_of(p, s)
  expect_identical(qp_solve_model(m)$status, "optimal")
  singular <- matrix(c(1, 1, 1, 1), 2)
  expect_error(
    qp_update(m, H = singular),
    class = "zuqp_setup_error"
  )
  err <- tryCatch(qp_update(m, H = singular), error = identity)
  expect_match(conditionMessage(err), "nonconvex", fixed = TRUE)
  expect_error(
    cold_of(updated(p, list(H = singular)), s),
    class = "zuqp_setup_error"
  )
  for (i in 1:2) {
    res <- qp_solve_model(m)
    expect_identical(res$status, "nonconvex")
    expect_identical(res$code, -5L)
    expect_false(res$success)
    expect_true(all(is.na(res$x)))
  }
  # An update of another part does not clear it: H is still singular.
  expect_error(qp_update(m, f = c(-2, -1)), class = "zuqp_setup_error")
  expect_identical(qp_solve_model(m)$status, "nonconvex")
  qp_update(m, H = diag(c(2, 1)))
  p <- updated(p, list(H = diag(c(2, 1)), f = c(-2, -1)))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p, s)),
    character()
  )
})

test_that("a solve after an iteration limit goes on from its working set (D22)", {
  # Every bound of a box is active at the solution, and a solve changes the
  # working set by one constraint an iteration, so iter_limit = 4 stops
  # short of it. The working set is kept after every status, so solving
  # again goes on from where the last solve stopped, and reaches the cold
  # solve's optimum; a model that started each solve afresh never would.
  n <- 10
  p <- qp_problem(diag(n), rep(-10, n), lower = 0, upper = seq_len(n) / n)
  s <- qp_settings(iter_limit = 4)
  expect_identical(cold_of(p, s)$status, "iteration_limit")
  m <- model_of(p, s)
  solve_until_optimal <- function() {
    statuses <- character()
    for (i in 1:12) {
      res <- qp_solve_model(m)
      statuses <- c(statuses, res$status)
      if (res$success) break
    }
    list(res = res, statuses = statuses)
  }
  out <- solve_until_optimal()
  expect_identical(out$statuses[[1]], "iteration_limit")
  expect_gt(length(out$statuses), 1)
  expect_identical(out$res$status, "optimal")
  expect_identical(warm_cold_diff(p, out$res, cold_of(p)), character())
  # After an update to an f whose minimum is inside the box, every bound
  # leaves the working set, one an iteration, from where the last solve
  # left it.
  qp_update(m, f = -seq_len(n) / (4 * n))
  p <- updated(p, list(f = -seq_len(n) / (4 * n)))
  out <- solve_until_optimal()
  expect_identical(out$statuses[[1]], "iteration_limit")
  expect_identical(out$res$status, "optimal")
  expect_identical(warm_cold_diff(p, out$res, cold_of(p)), character())
})

test_that("an update that would change an equality's status is refused, and the model kept", {
  p <- qp_problem(
    diag(3),
    c(-1, -1, -1),
    A = rbind(c(1, 1, 1), c(1, -1, 0)),
    bl = c(1, -Inf),
    bu = c(1, 0.5),
    lower = c(0, 0, 0.25),
    upper = c(1, 1, 0.25)
  )
  twins <- twin_models(p)
  m <- twins$m
  control <- twins$control
  qp_solve_model(m)
  qp_solve_model(control)
  refused <- list(
    # The equality row 1 made an inequality, or moved off equality on one
    # side only.
    list(bl = c(0, -Inf), bu = c(1, 0.5)),
    list(bu = c(2, 0.5)),
    # The inequality row 2 made an equality.
    list(bl = c(1, 0.5)),
    # The fixed variable 3 freed, and variable 1 fixed.
    list(upper = c(1, 1, 0.5)),
    list(lower = c(1, 0, 0.25)),
    # With a valid update of f beside it: nothing is taken.
    list(f = c(5, 5, 5), bu = c(2, 0.5))
  )
  classes <- vapply(
    refused,
    function(changes) {
      class(tryCatch(update_with(m, changes), error = identity))[[1]]
    },
    ""
  )
  expect_identical(classes, rep("zuqp_invalid_argument", length(refused)))
  err <- tryCatch(update_with(m, list(bu = c(2, 0.5))), error = identity)
  expect_match(conditionMessage(err), "equalit", fixed = TRUE)
  expect_match(conditionMessage(err), "qp_model()", fixed = TRUE)
  # An equality moved as an equality is an update like any other.
  expect_identical(untimed(qp_solve_model(m)), untimed(qp_solve_model(control)))
  qp_update(m, bl = c(0.75, -Inf), bu = c(0.75, 0.5))
  p <- updated(p, list(bl = c(0.75, -Inf), bu = c(0.75, 0.5)))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
})

test_that("qp_update(H =) on a linear program's model is refused before DAQP sees it", {
  # DAQP writes through a null pointer there (zuqp#19, D22).
  p <- qp_problem(
    NULL,
    c(1, 1),
    A = matrix(1, 1, 2),
    bl = 1,
    lower = 0,
    upper = 2
  )
  twins <- twin_models(p)
  m <- twins$m
  first <- qp_solve_model(m)
  qp_solve_model(twins$control)
  expect_error(qp_update(m, H = diag(2)), class = "zuqp_invalid_argument")
  expect_error(
    qp_update(m, f = c(2, 1), H = diag(2)),
    class = "zuqp_invalid_argument"
  )
  # The C guard, for a caller that skips the R one.
  expect_error(
    .Call(zqp_model_update, m$ptr, NULL, NULL, NULL, NULL, NULL, diag(2), NULL),
    class = "zuqp_invalid_argument"
  )
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
  # The rest of the model updates as before.
  qp_update(m, f = c(2, 1))
  p <- updated(p, list(f = c(2, 1)))
  warm <- qp_solve_model(m)
  cold <- cold_of(p)
  expect_identical(warm$status, cold$status)
  expect_equal(warm$x, cold$x, tolerance = 1e-8)
  expect_identical(first$status, "optimal")
})

test_that("a model made with f = NULL takes later updates of f (zuqp#20)", {
  p <- qp_problem(diag(2), NULL, lower = c(-2, -2), upper = c(2, 2))
  m <- model_of(p)
  expect_identical(qp_solve_model(m)$x, c(0, 0))
  diffs <- character()
  for (f in list(c(-1, 1), c(3, 0.5), c(0, -5))) {
    qp_update(m, f = f)
    p <- updated(p, list(f = f))
    d <- warm_cold_diff(p, qp_solve_model(m), cold_of(p))
    diffs <- c(diffs, d)
  }
  expect_identical(diffs, character())
  expect_identical(qp_solve_model(m)$x, c(0, 2))
})

test_that("qp_update() returns its model invisibly, and NULL changes nothing", {
  twins <- twin_models(seq_problem())
  m <- twins$m
  expect_invisible(qp_update(m, f = c(-1, -1)))
  expect_identical(qp_update(m, f = c(-1, -1)), m)
  expect_identical(qp_update(m), m)
  expect_identical(
    qp_update(
      m,
      f = NULL,
      bl = NULL,
      bu = NULL,
      lower = NULL,
      upper = NULL,
      H = NULL,
      A = NULL
    ),
    m
  )
  # The same f as before, and nothing: the control was never updated.
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
})

test_that("a model restored by readRDS() or unserialize() is a zuqp_invalid_model", {
  m <- model_of(seq_problem())
  qp_solve_model(m)
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(m, path)
  restored <- list(
    readRDS(path),
    unserialize(serialize(m, NULL))
  )
  for (r in restored) {
    expect_s3_class(r, "zuqp_model")
    for (f in list(
      function() qp_solve_model(r),
      function() qp_update(r, f = c(1, 1)),
      function() qp_update(r)
    )) {
      err <- tryCatch(f(), error = identity)
      expect_s3_class(err, "zuqp_invalid_model")
      expect_s3_class(err, "zuqp_invalid_argument")
      expect_s3_class(err, "zuqp_error")
      expect_match(conditionMessage(err), "qp_model()", fixed = TRUE)
    }
    expect_match(format(r)[[1]], "invalid", fixed = TRUE)
  }
  # The original is untouched by its copies' fate.
  expect_identical(qp_solve_model(m)$status, "optimal")
})

test_that("anything but a model is refused, and a forged one is invalid", {
  for (x in list(NULL, list(), 1, "m", qp_solve(diag(2), c(1, 1)))) {
    expect_error(qp_solve_model(x), class = "zuqp_invalid_argument")
    expect_error(qp_update(x, f = c(1, 1)), class = "zuqp_invalid_argument")
  }
  m <- model_of(seq_problem())
  forged <- list(
    structure(list(ptr = 1), class = "zuqp_model"),
    structure(list(), class = "zuqp_model"),
    # An external pointer, but not a model's: a null one, and another tag.
    structure(list(ptr = new("externalptr")), class = "zuqp_model"),
    structure(
      list(ptr = .Call(zqp_test_foreign_pointer)),
      class = "zuqp_model"
    )
  )
  for (x in forged) {
    expect_error(qp_solve_model(x), class = "zuqp_invalid_model")
    expect_error(qp_update(x, f = c(1, 1)), class = "zuqp_invalid_model")
    expect_match(format(x)[[1]], "invalid", fixed = TRUE)
  }
  expect_identical(qp_solve_model(m)$status, "optimal")
})

test_that("copies of a model share its workspace", {
  p <- seq_problem()
  m <- model_of(p)
  copy <- m
  qp_update(copy, f = c(-3, 1))
  p <- updated(p, list(f = c(-3, 1)))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
  # Inside a list, and through a function's argument, too.
  holder <- list(model = m)
  (function(x) qp_update(x, bl = -1, bu = 1))(holder$model)
  p <- updated(p, list(bl = -1, bu = 1))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
})

test_that("a problem infeasible at setup makes a model whose solves say so, until updated", {
  # 0 x = 1: DAQP's setup returns -1, which is a status (D19), as in
  # qp_solve().
  p <- qp_problem(diag(2), c(1, 1), A = matrix(0, 1, 2), bl = 1, bu = 1)
  expect_identical(cold_of(p)$status, "infeasible")
  m <- model_of(p)
  expect_s3_class(m, "zuqp_model")
  for (i in 1:2) {
    res <- qp_solve_model(m)
    expect_identical(res$status, "infeasible")
    expect_true(all(is.na(res$x)))
  }
  # Updates before DAQP accepts the problem are kept, and the one that makes
  # it consistent sets the model up.
  qp_update(m, f = c(-1, 2))
  expect_identical(qp_solve_model(m)$status, "infeasible")
  qp_update(m, A = matrix(1, 1, 2))
  p <- updated(p, list(f = c(-1, 2), A = matrix(1, 1, 2)))
  warm <- qp_solve_model(m)
  expect_identical(warm$status, "optimal")
  expect_identical(warm_cold_diff(p, warm, cold_of(p)), character())
  # And from there it is a model like any other.
  qp_update(m, f = c(1, -1))
  p <- updated(p, list(f = c(1, -1)))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
})

test_that("an update sets up a model DAQP found infeasible, and raises as setup does", {
  # The update that makes the problem consistent is set up there, so a
  # refusal other than infeasibility is qp_update()'s zuqp_setup_error, as
  # for a model DAQP had set up; the solves then report the status.
  s <- qp_settings(eps_prox = 0)
  m <- qp_model(
    diag(2),
    c(1, 1),
    A = matrix(0, 1, 2),
    bl = 1,
    bu = 1,
    settings = s
  )
  expect_identical(qp_solve_model(m)$status, "infeasible")
  err <- tryCatch(
    qp_update(m, H = matrix(1, 2, 2), A = matrix(1, 1, 2)),
    error = identity
  )
  expect_s3_class(err, "zuqp_setup_error")
  expect_match(conditionMessage(err), "nonconvex", fixed = TRUE)
  res <- qp_solve_model(m)
  expect_identical(res$status, "nonconvex")
  # The setup this solve redid is timed; one that succeeds is not repeated.
  qp_update(m, H = diag(2))
  p <- qp_problem(diag(2), c(1, 1), A = matrix(1, 1, 2), bl = 1, bu = 1)
  res <- qp_solve_model(m)
  expect_identical(warm_cold_diff(p, res, cold_of(p, s)), character())
  expect_identical(res$setup_time, 0)
})

test_that("a setup DAQP refuses for another reason is a zuqp_setup_error, as in qp_solve()", {
  s <- qp_settings(eps_prox = 0)
  singular <- matrix(c(1, 1, 1, 1), 2)
  expect_error(
    qp_model(singular, c(1, 1), settings = s),
    class = "zuqp_setup_error"
  )
  err <- tryCatch(qp_model(singular, c(1, 1), settings = s), error = identity)
  expect_match(conditionMessage(err), "nonconvex", fixed = TRUE)
  expect_error(
    qp_solve(singular, c(1, 1), settings = s),
    class = "zuqp_setup_error"
  )
})

test_that("qp_update() refuses a change of dimensions and invalid values, and keeps the model", {
  p <- seq_problem()
  twins <- twin_models(p)
  m <- twins$m
  qp_solve_model(m)
  qp_solve_model(twins$control)
  asym <- matrix(c(1, 0.5, 0, 1), 2)
  refused <- list(
    list(f = c(1, 1, 1)),
    list(f = 1),
    list(f = numeric()),
    list(f = c(1, NA)),
    list(f = c(1, NaN)),
    list(f = c(1, Inf)),
    list(f = c("a", "b")),
    list(f = factor(c(1, 2))),
    list(f = list(1, 2)),
    list(lower = c(0, 0, 0)),
    list(lower = c(0, NA)),
    list(lower = c(Inf, 0)),
    list(upper = c(2, -Inf)),
    list(upper = c(1e30, 2)),
    list(lower = c(3, 0)),
    list(lower = "0"),
    list(lower = numeric()),
    list(upper = numeric()),
    list(bl = c(0, 0)),
    list(bl = numeric()),
    list(bu = numeric()),
    list(bl = NA_real_),
    list(bl = 5),
    list(bu = -Inf),
    list(bu = -2e30),
    list(H = diag(3)),
    list(H = matrix(1, 2, 3)),
    list(H = asym),
    list(H = matrix(c(1, NA, NA, 1), 2)),
    list(H = matrix(TRUE, 2, 2)),
    list(H = c(1, 0, 0, 1)),
    list(H = as.data.frame(diag(2))),
    list(A = matrix(1, 2, 2)),
    list(A = matrix(1, 1, 3)),
    list(A = c(1, 1)),
    list(A = matrix(c(1, Inf), 1)),
    list(A = matrix(c(TRUE, FALSE), 1)),
    # One invalid argument beside valid ones: nothing is taken.
    list(f = c(-5, -5), lower = c(1, 1), upper = c(2, NA))
  )
  classes <- vapply(
    refused,
    function(changes) {
      class(tryCatch(update_with(m, changes), error = identity))[[1]]
    },
    ""
  )
  names(classes) <- vapply(
    refused,
    function(x) paste(names(x), collapse = "+"),
    ""
  )
  expect_identical(
    classes,
    stats::setNames(
      rep("zuqp_invalid_argument", length(refused)),
      names(classes)
    )
  )
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
})

test_that("the model's C entry points refuse on their own what R never sends them", {
  # qp_update() checks every argument before C sees it, so these reach C
  # only from a direct .Call(): C refuses them anyway, and the model is
  # kept.
  p <- seq_problem()
  twins <- twin_models(p)
  m <- twins$m
  qp_solve_model(m)
  qp_solve_model(twins$control)
  update_c <- function(
    f = NULL,
    bl = NULL,
    bu = NULL,
    lower = NULL,
    upper = NULL,
    H = NULL,
    A = NULL
  ) {
    .Call(zqp_model_update, m$ptr, f, bl, bu, lower, upper, H, A)
  }
  internal <- list(
    list(f = c("a", "b")),
    list(f = 1),
    list(lower = c(0L, 0L)),
    list(bu = c(1, 2)),
    list(H = diag(3)),
    list(A = matrix(1, 2, 2)),
    list(A = matrix(1, 1, 3)),
    list(A = c(1, 1)),
    list(A = matrix(1L, 1, 2))
  )
  classes <- vapply(
    internal,
    function(args) {
      class(tryCatch(do.call(update_c, args), error = identity))[[1]]
    },
    ""
  )
  expect_identical(classes, rep("zuqp_internal_error", length(internal)))
  # A model without rows has no A to update, whatever its shape (#12).
  free <- model_of(qp_problem(diag(2), c(-1, -1)))
  expect_error(
    .Call(zqp_model_update, free$ptr, NULL, NULL, NULL, NULL, NULL, NULL,
          matrix(1, 0, 2)),
    class = "zuqp_internal_error"
  )
  # A crossed side that C holds as infinite is named as R wrote it.
  crossed <- function(...) {
    err <- tryCatch(update_c(...), error = identity)
    expect_s3_class(err, "zuqp_invalid_argument")
    conditionMessage(err)
  }
  expect_match(crossed(lower = c(Inf, 0)), "at 1, Inf > 2.", fixed = TRUE)
  expect_match(crossed(upper = c(-Inf, 2)), "at 1, 0 > -Inf.", fixed = TRUE)
  # Nothing given changes nothing.
  expect_null(update_c())
  # Pointers that are not a model's.
  expect_error(.Call(zqp_model_solve, 1, FALSE), class = "zuqp_invalid_model")
  expect_error(
    .Call(zqp_model_update, "m", NULL, NULL, NULL, NULL, NULL, NULL, NULL),
    class = "zuqp_invalid_model"
  )
  expect_null(.Call(zqp_model_state, 1))
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
})

test_that("qp_update() takes integer, recycled and Matrix input as qp_solve() does", {
  p <- seq_problem()
  m <- model_of(p)
  qp_update(m, f = c(-2L, -1L), lower = 0L, upper = 2L, bl = 0L, bu = 2L)
  p <- updated(p, list(f = c(-2, -1), lower = 0, upper = 2, bl = 0, bu = 2))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
  # A one-column matrix as A %*% x gives, for f and the sides.
  qp_update(m, f = matrix(c(-1, -3), 2), bu = matrix(1.5))
  p <- updated(p, list(f = c(-1, -3), bu = 1.5))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
  skip_if_not_installed("Matrix")
  H <- Matrix::Matrix(c(2, 0.5, 0.5, 1), 2)
  qp_update(m, H = H, A = Matrix::Matrix(c(1, 2), 1))
  p <- updated(p, list(H = as.matrix(H), A = matrix(c(1, 2), 1)))
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
})

test_that("qp_model() refuses what qp_solve() refuses, with the same class and message", {
  # qp_model() validates through zqp_prepare(), as qp_solve() does; the
  # oracle is qp_solve() on the same arguments.
  bad <- list(
    list(H = matrix(1, 2, 3), f = c(1, 1)),
    list(H = diag(2), f = c(1, NA)),
    list(H = matrix(c(1, 0.5, 0, 1), 2), f = c(1, 1)),
    list(H = NULL, f = NULL),
    list(H = diag(2), f = c(1, 1), lower = c(1, 1), upper = c(0, 0)),
    list(H = diag(2), f = c(1, 1), A = matrix(1, 1, 3)),
    list(H = diag(2), f = c(1, 1), bl = 1),
    list(H = diag(2), f = c(1, 1), upper = 1e30),
    list(H = diag(2), f = c(1, 1), settings = list()),
    list(H = as.data.frame(diag(2)), f = c(1, 1))
  )
  conditions <- function(fun) {
    lapply(bad, function(args) {
      e <- tryCatch(do.call(fun, args), error = identity)
      list(class = class(e), message = conditionMessage(e))
    })
  }
  expect_identical(conditions(qp_model), conditions(qp_solve))
})

test_that("an R error inside qp_update() leaves the model as it was (unwind)", {
  # The error comes after f is checked and before the bounds are: an update
  # that takes f before it has checked the rest fails this.
  p <- seq_problem()
  twins <- twin_models(p)
  m <- twins$m
  qp_solve_model(m)
  qp_solve_model(twins$control)
  local_mocked_bindings(
    zqp_update_side = function(...) stop("injected")
  )
  expect_error(
    qp_update(m, f = c(5, 5), lower = c(0.5, 0.5)),
    "injected",
    fixed = TRUE
  )
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
})

test_that("a forked child's updates and solves leave the parent's model as it was (fork)", {
  # fork() does not exist on Windows; the Linux and macOS legs run this.
  skip_on_os("windows")
  # Under valgrind a forked child leaves by _exit(), and the thread state of
  # the parent's threads (cli's, for one) then shows as possibly lost in the
  # child: that is the fork, not a leak, as zufft found. Every other Linux and
  # macOS leg runs this.
  skip_if(
    grepl("vgpreload", Sys.getenv("LD_PRELOAD")),
    "running under valgrind"
  )
  p <- seq_problem()
  twins <- twin_models(p)
  m <- twins$m
  qp_solve_model(m)
  qp_solve_model(twins$control)
  job <- parallel::mcparallel({
    qp_update(m, f = c(-3, 1), bl = -1, bu = 1)
    qp_solve_model(m)
  })
  child <- parallel::mccollect(job)[[1]]
  # The child solved its own copy: the cold solve of its problem.
  q <- updated(p, list(f = c(-3, 1), bl = -1, bu = 1))
  expect_s3_class(child, "zuqp_result")
  expect_identical(warm_cold_diff(q, child, cold_of(q)), character())
  # The parent's model is as the control's.
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
  # An update of H makes DAQP read f, A and the sides again from the
  # model's arrays, so this also sees a child's write into memory the two
  # processes share.
  qp_update(m, H = p$H)
  qp_update(twins$control, H = p$H)
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
})

test_that("a model is freed once, when its last copy is collected (owner)", {
  # The finalizer frees DAQP's workspace and the model's arrays; the full
  # profile runs this under valgrind and AddressSanitizer, which see a
  # double free or a leak.
  gc()
  start <- model_counts()
  m <- model_of(seq_problem())
  copy <- m
  expect_identical(model_counts() - start, c(1L, 0L))
  rm(m)
  gc()
  # The copy holds the workspace.
  expect_identical(model_counts() - start, c(1L, 0L))
  expect_identical(qp_solve_model(copy)$status, "optimal")
  rm(copy)
  gc()
  expect_identical(model_counts() - start, c(1L, 1L))
  gc()
  expect_identical(model_counts() - start, c(1L, 1L))
  # A model whose setup DAQP refused as infeasible has no workspace, and one
  # whose setup raised an error was never returned: each is freed once too.
  m <- model_of(qp_problem(
    diag(2),
    c(1, 1),
    A = matrix(0, 1, 2),
    bl = 1,
    bu = 1
  ))
  try(
    qp_model(matrix(1, 2, 2), c(1, 1), settings = qp_settings(eps_prox = 0)),
    silent = TRUE
  )
  rm(m)
  gc()
  expect_identical(model_counts() - start, c(3L, 3L))
})

test_that("a model whose allocation fails is refused and freed (#12)", {
  # zqp_test_model_fail_alloc fails the k-th allocation of the next model
  # (src/zqp_model_run.c): the model, then H, f, A, the two sides and the
  # sense, so seven for seq_problem() and six for an LP, which has no H; a
  # QP with a binary has exact regularisation's reg and f_user too, nine
  # (zuqp#35). Each failure must be a zuqp_error, raised before DAQP is set
  # up, with what was allocated freed by the finalizer, once: the counters
  # move by the same amount. k one past the last allocation fails nothing,
  # and the model solves as the cold solve, or for the binary to the optimum
  # worked out by hand: x1 = 0 leaves x2 = 1, value -0.5, and x1 = 1 leaves
  # x2 = 0.5, value -0.3 + 0.125 - 0.5 = -0.675. Only the next model is
  # armed, so the one after a failure is made. The full profile runs this
  # under valgrind and AddressSanitizer, which see a leak or a double free.
  # Collected and asserted once, for gctorture.
  withr::defer(fail_model_alloc(0L))
  lp <- qp_problem(
    NULL,
    c(1, 1),
    A = matrix(1, 1, 2),
    bl = -1,
    bu = 3,
    lower = c(0, 0),
    upper = c(2, 2)
  )
  binary <- qp_problem(
    diag(c(0, 1)),
    c(-0.3, -1),
    A = matrix(1, 1, 2),
    bl = -Inf,
    bu = 1.5,
    lower = c(0, -2),
    upper = c(1, 2)
  )
  binary$binary <- 1L
  cold_diff <- function(problem, warm) {
    warm_cold_diff(problem, warm, cold_of(problem))
  }
  by_hand <- function(problem, warm) {
    if (
      !isTRUE(warm$success) ||
        max(abs(warm$x - c(1, 0.5))) > 1e-9 ||
        abs(warm$value + 0.675) > 1e-9
    ) {
      sprintf("status %s, x %s", warm$status, toString(warm$x))
    }
  }
  cases <- list(
    qp = list(
      problem = seq_problem(),
      allocations = 7L,
      make = model_of,
      diff = cold_diff
    ),
    lp = list(
      problem = lp,
      allocations = 6L,
      make = model_of,
      diff = cold_diff
    ),
    binary = list(
      problem = binary,
      allocations = 9L,
      make = model_binary,
      diff = by_hand
    )
  )
  message <- "zuqp could not allocate memory for the model."
  wrong <- character()
  for (name in names(cases)) {
    problem <- cases[[name]]$problem
    for (k in seq_len(cases[[name]]$allocations + 1L)) {
      what <- sprintf("%s, allocation %d", name, k)
      gc()
      start <- model_counts()
      fail_model_alloc(k)
      make <- cases[[name]]$make
      made <- tryCatch(make(problem), zuqp_error = function(e) e)
      fails <- k <= cases[[name]]$allocations
      if (fails) {
        if (!inherits(made, "zuqp_alloc_error") ||
            !identical(conditionMessage(made), message)) {
          wrong <- c(wrong, paste(what, "was not refused as out of memory"))
        }
        # The next model is not armed.
        made <- tryCatch(make(problem), zuqp_error = function(e) e)
      }
      if (!inherits(made, "zuqp_model")) {
        wrong <- c(wrong, paste(what, "left the next model unmade"))
      } else {
        d <- cases[[name]]$diff(problem, qp_solve_model(made))
        if (length(d) > 0) wrong <- c(wrong, paste(what, d))
      }
      rm(made)
      gc()
      # A failed first allocation makes no model; any later one makes one
      # that the finalizer frees.
      counted <- 1L + (fails && k > 1L)
      if (!identical(model_counts() - start, c(counted, counted))) {
        wrong <- c(wrong, sprintf(
          "%s: made and freed %s, not %d each",
          what,
          paste(model_counts() - start, collapse = " and "),
          counted
        ))
      }
    }
  }
  expect_identical(wrong, character())
})

test_that("format() and print() describe a model without solving it", {
  m <- model_of(seq_problem())
  expect_identical(
    format(m),
    c(
      "<zuqp_model> 2 variables, 1 row of A",
      "  equalities  0",
      "  solves      0"
    )
  )
  qp_solve_model(m)
  expect_identical(
    format(m)[[3]],
    "  solves      1, the last optimal"
  )
  qp_update(m, bl = 4.5, bu = 6)
  qp_solve_model(m)
  expect_identical(format(m)[[3]], "  solves      2, the last infeasible")
  lp <- qp_model(
    NULL,
    c(1, 1),
    A = rbind(c(1, 1), c(1, -1)),
    bl = c(1, 0),
    bu = c(1, Inf),
    lower = 0
  )
  expect_identical(
    format(lp)[1:2],
    c(
      "<zuqp_model> linear program, 2 variables, 2 rows of A",
      "  equalities  1"
    )
  )
  expect_output(out <- print(m), "<zuqp_model> 2 variables", fixed = TRUE)
  expect_identical(out, m)
  expect_output(expect_invisible(print(m)))
  expect_snapshot(print(lp))
})

test_that("format() gives the exit flag of a status zuqp does not know", {
  # DAQP v0.12.1 returns no such flag (test-status.R), so C's state is
  # replaced by one that has it.
  m <- model_of(seq_problem())
  state <- zqp_model_state_of(m$ptr)
  state$solves <- 3L
  state$last_code <- 99L
  state$last_status <- "unknown"
  local_mocked_bindings(zqp_model_state_of = function(ptr) state)
  expect_identical(
    format(m)[[3]],
    "  solves      3, the last unknown (DAQP exit flag 99)"
  )
})

test_that("a model without rows takes no sides of rows, and empty ones change nothing", {
  p <- qp_problem(diag(2), c(-1, -1), lower = c(0, 0), upper = c(2, 2))
  twins <- twin_models(p)
  m <- twins$m
  for (side in c("bl", "bu")) {
    expect_error(
      do.call(qp_update, stats::setNames(list(m, 1), c("m", side))),
      class = "zuqp_invalid_argument"
    )
  }
  # Empty sides and an empty A are taken, as qp_solve() takes them.
  expect_invisible(qp_update(m, bl = numeric(), bu = numeric()))
  expect_invisible(qp_update(m, A = matrix(0, 0, 2)))
  expect_error(
    qp_update(m, A = matrix(0, 0, 3)),
    class = "zuqp_invalid_argument"
  )
  expect_identical(
    untimed(qp_solve_model(m)),
    untimed(qp_solve_model(twins$control))
  )
  expect_identical(
    warm_cold_diff(p, qp_solve_model(m), cold_of(p)),
    character()
  )
})

test_that("qp_update()'s messages print numbers as text, whatever the options", {
  # One message built in R (the lengths), one in C (the crossed sides).
  m <- model_of(seq_problem())
  msgs <- function() {
    vapply(
      list(
        list(f = c(1, 2, 3)),
        list(lower = c(2.5, 0)),
        list(H = diag(3))
      ),
      function(changes) {
        conditionMessage(tryCatch(update_with(m, changes), error = identity))
      },
      ""
    )
  }
  plain <- msgs()
  expect_match(plain[[1]], "length 2, as the model's; it has 3", fixed = TRUE)
  expect_match(plain[[2]], "at 1, 2.5 > 2.", fixed = TRUE)
  expect_match(
    plain[[3]],
    "must be 2 by 2, as the model's is; it is 3 by 3",
    fixed = TRUE
  )
  withr::local_options(OutDec = ",", scipen = -5, digits = 3)
  expect_identical(msgs(), plain)
  withr::local_locale(c(LC_COLLATE = "C", LC_CTYPE = "C"))
  expect_identical(msgs(), plain)
})

test_that("qp_model() warns above 5000 variables and refuses past 46339, as qp_solve()", {
  # The model's C is replaced by a recorder: a dense model of 5001 variables
  # needs 100 MB.
  seen <- NULL
  local_mocked_bindings(
    zqp_call_model = function(problem, settings) {
      seen <<- length(problem$f)
      "made"
    }
  )
  for (n in c(4999, 5000)) {
    expect_no_warning(out <- qp_model(NULL, rep(1, n), lower = 0))
    expect_identical(out, "made")
  }
  expect_warning(
    out <- qp_model(NULL, rep(1, 5001), lower = 0),
    class = "zuqp_large_problem"
  )
  expect_identical(seen, 5001L)
  for (n in c(46338, 46339)) {
    expect_warning(
      out <- qp_model(NULL, rep(1, n), lower = 0),
      class = "zuqp_large_problem"
    )
    expect_identical(seen, as.integer(n))
  }
  seen <- NULL
  expect_error(
    qp_model(NULL, rep(1, 46340), lower = 0),
    class = "zuqp_invalid_argument"
  )
  expect_null(seen)
})
