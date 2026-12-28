# qp_settings() (design section 5): every field of DAQPSettings at the pin,
# under DAQP's name and default, then zuqp's own `polish` (D20). The oracles
# are DAQP's own daqp_default_settings(), read through C
# (zqp_default_settings), and the struct in types.h; what reaches DAQP is
# read back from the struct C fills (zqp_settings_roundtrip), and `polish`
# from the problem C packs (zqp_test_pack).

test_that("qp_settings() is daqp_default_settings(), all 19 fields, then polish", {
  daqp <- .Call(zqp_default_settings)
  expect_length(daqp, 19)
  ours <- qp_settings()
  expect_s3_class(ours, "zuqp_settings")
  expect_identical(names(ours), c(names(daqp), "polish"))
  expect_identical(unclass(ours)[names(daqp)], daqp)
  # And so are the types: integer for DAQP's int fields, double for the
  # rest.
  expect_identical(
    vapply(ours, typeof, "")[names(daqp)],
    vapply(daqp, typeof, "")
  )
  # zuqp's own setting is off unless asked for.
  expect_identical(ours$polish, FALSE)
})

test_that("the fields are DAQPSettings's, in its order", {
  dir <- zuqp_source_dir()
  skip_if(is.null(dir), "the package's sources are not beside its tests")
  lines <- readLines(file.path(
    dir,
    "src",
    "vendor",
    "daqp",
    "include",
    "types.h"
  ))
  end <- grep("^\\}\\s*DAQPSettings;", lines)
  expect_length(end, 1)
  start <- max(grep("^typedef struct\\s*\\{", lines[seq_len(end)]))
  body <- lines[(start + 1):(end - 1)]
  body <- sub("//.*$", "", body)
  decl <- regmatches(
    body,
    regexec("^\\s*(c_float|int)\\s+([a-z_]+);", body)
  )
  decl <- decl[lengths(decl) == 3]
  fields <- vapply(decl, `[[`, "", 3)
  types <- vapply(decl, `[[`, "", 2)
  expect_identical(names(qp_settings()), c(fields, "polish"))
  expect_identical(
    unname(vapply(qp_settings()[fields], typeof, "")),
    ifelse(types == "int", "integer", "double")
  )
})

test_that("every field reaches DAQP as given", {
  # Distinct values, none a default, read back from the struct C fills.
  given <- qp_settings(
    primal_tol = 1.5e-7,
    dual_tol = 2.5e-13,
    zero_tol = 3.5e-12,
    pivot_tol = 4.5e-9,
    progress_tol = 5.5e-15,
    cycle_tol = 11,
    iter_limit = 12345,
    fval_bound = 6.5e20,
    eps_prox = 7.5e-7,
    eta_prox = 8.5e-2,
    rho_soft = 9.5e-7,
    rel_subopt = 0.125,
    abs_subopt = 0.25,
    sing_tol = 1.25e-10,
    refactor_tol = 2.25e-8,
    time_limit = 3.25,
    w_soft = 4.25,
    eq_reduction = 1,
    presolve = 0,
    polish = TRUE
  )
  back <- .Call(zqp_settings_roundtrip, given)
  expect_identical(back, unclass(given)[names(back)])
  expect_identical(names(back), setdiff(names(given), "polish"))
  expect_identical(back$primal_tol, 1.5e-7)
  expect_identical(back$iter_limit, 12345L)
  expect_identical(back$eq_reduction, 1L)
  expect_identical(back$presolve, 0L)
  defaults <- .Call(zqp_default_settings)
  for (name in names(defaults)) {
    expect_false(identical(back[[name]], defaults[[name]]), label = name)
  }
  # polish is zuqp's, not DAQP's: it reaches the problem C packs.
  p <- valid_args()
  for (polish in c(TRUE, FALSE)) {
    v <- daqp_view(p, settings = qp_settings(polish = polish))
    expect_identical(v$polish, polish)
  }
})

test_that("a solve uses the settings given", {
  # iter_limit and time_limit change the outcome of the same problem.
  args <- list(diag(40), rep(1, 40), lower = 0)
  expect_identical(do.call(qp_solve, args)$status, "optimal")
  res <- do.call(
    qp_solve,
    c(args, list(settings = qp_settings(iter_limit = 10)))
  )
  expect_identical(res$status, "iteration_limit")
  expect_identical(res$iterations, 10L)
  # eps_prox = 0 turns off the regularisation a singular H needs.
  H <- diag(c(1, 0))
  expect_true(qp_solve(H, c(1, 1), lower = -1, upper = 1)$regularised)
  expect_error(
    qp_solve(
      H,
      c(1, 1),
      lower = -1,
      upper = 1,
      settings = qp_settings(eps_prox = 0)
    ),
    class = "zuqp_setup_error"
  )
})

test_that("Inf is DAQP's spelling of no bound and no limit", {
  s <- qp_settings(time_limit = Inf, fval_bound = Inf)
  expect_identical(s$time_limit, 0)
  expect_identical(s$fval_bound, 1e30)
  back <- .Call(zqp_settings_roundtrip, s)
  expect_identical(back$time_limit, 0)
  expect_identical(back$fval_bound, 1e30)
})

test_that("presolve takes TRUE and FALSE as 1 and 0", {
  expect_identical(qp_settings(presolve = TRUE)$presolve, 1L)
  expect_identical(qp_settings(presolve = FALSE)$presolve, 0L)
  expect_identical(qp_settings(presolve = 0)$presolve, 0L)
})

test_that("whole-number fields take doubles and become integers", {
  s <- qp_settings(iter_limit = 50, cycle_tol = 0, eq_reduction = -1)
  expect_identical(s$iter_limit, 50L)
  expect_identical(s$cycle_tol, 0L)
  expect_identical(s$eq_reduction, -1L)
  expect_identical(
    qp_settings(iter_limit = .Machine$integer.max)$iter_limit,
    .Machine$integer.max
  )
})

test_that("each field refuses what is not one number of its kind", {
  # Every field: NA, a string, a logical (presolve and polish aside), two
  # numbers, none, a list and a classed number; polish, which is TRUE or
  # FALSE, refuses a number and two logicals too.
  got <- character()
  for (name in names(qp_settings())) {
    bad <- list(
      NA,
      NA_real_,
      NaN,
      "1",
      c(1, 1),
      double(),
      list(1),
      as.difftime(1, units = "secs")
    )
    if (!name %in% c("presolve", "polish")) {
      bad <- c(bad, list(TRUE))
    }
    if (name == "polish") {
      bad <- c(
        bad,
        list(1, 0L, c(TRUE, FALSE), logical(), structure(TRUE, class = "x"))
      )
    }
    for (value in bad) {
      args <- list(value)
      names(args) <- name
      got[[paste(name, "=", deparse(value))]] <- outcome_class(do.call(
        qp_settings,
        args
      ))
    }
  }
  # One comparison for all of them: cheaper under gctorture than one
  # expectation each.
  expect_identical(
    got,
    setNames(rep("zuqp_invalid_argument", length(got)), names(got))
  )
})

test_that("each field refuses values outside its range", {
  refused <- list(
    primal_tol = list(-1e-6, Inf, -Inf),
    dual_tol = list(-1, Inf),
    zero_tol = list(-1, Inf),
    pivot_tol = list(-1, Inf),
    progress_tol = list(-1, Inf),
    cycle_tol = list(-1, 2.5, Inf, .Machine$integer.max + 1),
    iter_limit = list(0, -1, 2.5, Inf, .Machine$integer.max + 1, 1e10),
    fval_bound = list(-Inf),
    eps_prox = list(Inf, -Inf),
    eta_prox = list(Inf, -Inf),
    rho_soft = list(0, -1, Inf),
    rel_subopt = list(-0.1, Inf),
    abs_subopt = list(-0.1, Inf),
    sing_tol = list(-1, Inf),
    refactor_tol = list(-1, Inf),
    time_limit = list(-1, -Inf),
    w_soft = list(-1, Inf),
    eq_reduction = list(2, -2, 0.5, Inf),
    presolve = list(2, -1, 0.5)
  )
  # polish has no range: TRUE and FALSE are its only values (above).
  expect_setequal(names(refused), setdiff(names(qp_settings()), "polish"))
  got <- character()
  for (name in names(refused)) {
    for (value in refused[[name]]) {
      args <- list(value)
      names(args) <- name
      got[[paste(name, "=", value)]] <- outcome_class(do.call(
        qp_settings,
        args
      ))
    }
  }
  expect_identical(
    got,
    setNames(rep("zuqp_invalid_argument", length(got)), names(got))
  )
  # The range's own ends are accepted.
  expect_identical(qp_settings(primal_tol = 0)$primal_tol, 0)
  expect_identical(qp_settings(iter_limit = 1)$iter_limit, 1L)
  expect_identical(qp_settings(rho_soft = 1e-300)$rho_soft, 1e-300)
  expect_identical(qp_settings(fval_bound = -1e300)$fval_bound, -1e300)
  expect_identical(qp_settings(eps_prox = -1e300)$eps_prox, -1e300)
})

test_that("qp_solve() checks settings again after they are changed", {
  s <- qp_settings()
  s$iter_limit <- 0
  expect_error(
    qp_solve(diag(2), c(1, 1), settings = s),
    class = "zuqp_invalid_argument"
  )
  s <- qp_settings()
  s$primal_tol <- NA
  expect_error(
    qp_solve(diag(2), c(1, 1), settings = s),
    class = "zuqp_invalid_argument"
  )
  # zuqp's own field too: changed to NA, or taken out.
  s <- qp_settings()
  s$polish <- NA
  expect_error(
    qp_solve(diag(2), c(1, 1), settings = s),
    class = "zuqp_invalid_argument"
  )
  s <- qp_settings()
  s$polish <- NULL
  expect_error(
    qp_solve(diag(2), c(1, 1), settings = s),
    class = "zuqp_invalid_argument"
  )
  # A change that is valid is converted as qp_settings() would.
  s <- qp_settings()
  s$iter_limit <- 2
  s$time_limit <- Inf
  res <- qp_solve(diag(3), c(1, 1, 1), lower = 0, settings = s)
  expect_identical(res$status, "iteration_limit")
  expect_identical(res$iterations, 2L)
})

test_that("qp_settings() with no argument is the list its defaults build", {
  # The defaults passed by value go through every check; with no argument,
  # qp_settings() returns the list checked once, when zuqp is built
  # (zuqp#33).
  defaults <- lapply(formals(qp_settings), eval, envir = baseenv())
  expect_length(defaults, 20)
  expect_identical(qp_settings(), do.call(qp_settings, defaults))
  expect_identical(qp_settings(), qp_settings(polish = FALSE))
  # A wrapper that passes no argument through `...` gets it too.
  wrapper <- function(...) qp_settings(...)
  expect_identical(wrapper(), do.call(qp_settings, defaults))
})

test_that("the default settings are not checked again", {
  local_mocked_bindings(
    zqp_check_settings = function(...) stop("checked again")
  )
  p <- list(H = diag(2), f = c(1, -1), A = matrix(1, 1, 2), bl = 0, bu = 1)
  expect_identical(qp_solve(p$H, p$f)$status, "optimal")
  expect_identical(
    qp_solve(p$H, p$f, p$A, p$bl, p$bu, settings = qp_settings())$status,
    "optimal"
  )
  expect_identical(
    qp_solve_quadprog(p$H, -p$f, t(p$A), 0)$value,
    -1
  )
  model <- qp_model(p$H, p$f, p$A, p$bl, p$bu)
  expect_identical(qp_solve_model(model)$status, "optimal")
})

test_that("settings equal to the defaults once converted are the defaults", {
  # Not identical() to the defaults, so checked and converted again.
  s <- qp_settings()
  s$iter_limit <- 10000
  expect_identical(zqp_settings_arg(s, NULL), qp_settings())
  s <- qp_settings()
  s$presolve <- TRUE
  expect_identical(zqp_settings_arg(s, NULL), qp_settings())
  # An equal copy made elsewhere is identical() and needs no conversion.
  copy <- unserialize(serialize(qp_settings(), NULL))
  expect_identical(zqp_settings_arg(copy, NULL), qp_settings())
})
