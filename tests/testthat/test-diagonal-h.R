# zuqp#47: DAQP takes H for diagonal when every off-diagonal entry is at
# most zero_tol (1e-11) in size, an absolute test (utils.c:420), and drops
# them. zuqp scales H and f together by 2^k, the larger of max|H_ij| and
# max|f| into [1, 2), for a QP
# whose off-diagonal entries are all that small, one of them not 0, and whose
# H and f are below 1 in size (design section 8, D23). The oracles are a closed
# form, the KKT conditions of the problem at scale 1, and enumeration by
# hand.

test_that("a QP whose H DAQP would take for diagonal is solved, not its diagonal", {
  # The repro of zuqp#47: H = [[2, 1], [1, 2]] 1e-11, f = -(1, 1) 1e-11, box
  # +-10. The optimum is H^-1 (-f) = (1/3, 1/3), value -1e-11 / 3. On main
  # DAQP dropped the 1e-11 entries and returned (0.5, 0.5) as optimal.
  H <- matrix(c(2, 1, 1, 2), 2) * 1e-11
  f <- -c(1, 1) * 1e-11
  p <- qp_problem(H, f, lower = -10, upper = 10)
  res <- cold_of(p)
  v <- daqp_view(p)
  # With an upper bound of 0.2 both are held there, with duals
  # -(H x + f) = 0.4e-11 each (stationarity, helper-kkt.R).
  held <- cold_of(qp_problem(H, f, lower = -10, upper = 0.2))
  expect_identical(
    list(
      status = res$status,
      success = res$success,
      x = rel_err(res$x, c(1, 1) / 3) <= 1e-12,
      value = rel_err(res$value, -1e-11 / 3) <= 1e-12,
      f_exp = v$f_exp,
      H = identical(v$H, as.vector(H) * 2^36),
      f = identical(v$f, f * 2^36),
      held = list(held$status, held$x, held$duals[1:2]),
      duals = rel_err(held$duals[1:2], c(0.4, 0.4) * 1e-11) <= 1e-12
    ),
    list(
      status = "optimal",
      success = TRUE,
      x = TRUE,
      value = TRUE,
      f_exp = 36L,
      H = TRUE,
      f = TRUE,
      held = list("optimal", c(0.2, 0.2), held$duals[1:2]),
      duals = TRUE
    )
  )
})

test_that("H is scaled only when its off-diagonal entries are within zero_tol", {
  # Straddles of zero_tol, of max|H_ij| = 1 and of max|f| = 1: the larger of
  # max|H_ij| and max|f| goes into [1, 2), and k is at most 1023, as for an
  # LP. f_exp is the k DAQP's H and f were scaled by (daqp_view()).
  at <- function(d, h = 0.5, f = c(-0.25, -0.25), settings = qp_settings()) {
    H <- matrix(c(h, d, d, min(h, 0.5)), 2)
    v <- daqp_view(qp_problem(H, f, lower = -1, upper = 1), settings)
    c(v$f_exp, as.integer(identical(v$H, as.vector(H) * 2^v$f_exp)))
  }
  up <- 1e-11 * (1 + .Machine$double.eps)
  expect_gt(up, 1e-11)
  expect_identical(
    list(
      at_tol = at(1e-11),
      neg = at(-1e-11),
      above = at(up),
      diagonal = at(0),
      below_one = at(1e-12, h = 1 - 2^-53),
      one = at(1e-12, h = 1),
      own_tol = at(1e-11, settings = qp_settings(zero_tol = 1e-12)),
      own_above = at(1e-13, settings = qp_settings(zero_tol = 1e-12)),
      by_f = at(2^-41, h = 2^-40, f = c(0.25, 0)),
      f_one = at(2^-41, h = 2^-40, f = c(1, 0)),
      capped = at(2^-1065, h = 2^-1064, f = c(0, 0))
    ),
    list(
      at_tol = c(1L, 1L),
      neg = c(1L, 1L),
      above = c(0L, 1L),
      diagonal = c(0L, 1L),
      below_one = c(1L, 1L),
      one = c(0L, 1L),
      own_tol = c(0L, 1L),
      own_above = c(1L, 1L),
      by_f = c(2L, 1L),
      f_one = c(0L, 1L),
      capped = c(1023L, 1L)
    )
  )
})

test_that("a QP of tiny H and f is solved as at scale 1", {
  # hscale.R's families (zuqp#47): random problems, H positive definite or
  # semidefinite, H and f times s. A solution of s (H, f) with duals
  # `duals` is one of (H, f) with duals / s, the KKT conditions of the
  # problem at scale 1 (kkt_diff()) are the oracle, and its value is s
  # times that problem's. On main 1e-12 gave wrong optima as successes.
  withr::local_seed(21)
  out <- list()
  for (rank in c("pd", "semi")) {
    for (i in 1:8) {
      n <- sample(4:8, 1)
      b <- random_miqp(n, 1, 2, rank = if (rank == "pd") n else n - 2)
      p <- qp_problem(b$H, b$f, b$A, b$bl, b$bu, b$lower, b$upper)
      one <- cold_of(p)
      for (s in c(1e-12, 1e-15, 1e-100)) {
        res <- cold_of(updated(p, list(H = p$H * s, f = p$f * s)))
        back <- list(success = res$success, x = res$x, duals = res$duals / s)
        diff <- c(
          kkt_diff(p, back),
          if (isTRUE(res$success) && rel_err(res$value / s, one$value) > 1e-8) {
            sprintf("value %g, at scale 1 %g", res$value / s, one$value)
          }
        )
        if (length(diff)) out[[sprintf("%s %d at %g", rank, i, s)]] <- diff
      }
    }
  }
  expect_identical(out, list())
})

test_that("a model's H and f are scaled again after each update", {
  # A model holds H and f as DAQP has them, times 2^k; each update of f, H
  # or the bounds writes the caller's values and forms them again, so warm
  # equals cold (warm_cold_diff()) as k comes and goes and changes.
  H <- matrix(c(2, 1, 1, 2), 2)
  p <- qp_problem(H, c(-1, -1), lower = -10, upper = 10)
  m <- model_of(p)
  steps <- list(
    tiny = list(H = H * 1e-11, f = -c(1, 1) * 1e-11),
    f = list(f = c(-1, 0.5) * 1e-11),
    bounds = list(lower = c(-10, 0), upper = c(0.2, 10)),
    smaller = list(H = H * 1e-20, f = c(-1, 0.5) * 1e-20),
    back = list(H = H, f = c(-1, -1))
  )
  out <- list()
  for (name in names(steps)) {
    update_with(m, steps[[name]])
    p <- updated(p, steps[[name]])
    out[[name]] <- c(
      daqp_view(p)$f_exp,
      length(warm_cold_diff(p, qp_solve_model(m), cold_of(p), tol = 1e-10))
    )
    if (name == "tiny") {
      out$x <- rel_err(qp_solve_model(m)$x, c(1, 1) / 3) <= 1e-12
    }
  }
  # And the first step's warm solve against the closed form, (1/3, 1/3).
  expect_identical(
    out,
    list(
      tiny = c(36L, 0L),
      x = TRUE,
      f = c(36L, 0L),
      bounds = c(36L, 0L),
      smaller = c(66L, 0L),
      back = c(0L, 0L)
    )
  )
})

test_that("a branch and bound over a tiny H finds the enumerated optimum", {
  # x2 binary in {0, 1}, by hand: at x2 = 0, x1 = 1/2 and the value is
  # -2.5e-12; at x2 = 1, x1 = 0 and the value is 0. On main the incumbent
  # was (0.5, 1). In `apart`, x3 has no curvature and cost 0.3e-11 on
  # [-1, 1], so it is -1, and x4 is a binary of no curvature (exact
  # regularisation, zuqp#35) of cost 0.5e-11, so 0; (x1, x2) are the
  # repro's (1/3, 1/3). H is semidefinite, so DAQP's branch and bound is on
  # its proximal path and the leaf is solved again (D18 as amended), with
  # its costs scaled as H is.
  H <- matrix(c(2, 1, 1, 2), 2) * 1e-11
  coupled <- qp_problem(
    H,
    -c(1, 1) * 1e-11,
    lower = c(-10, 0),
    upper = c(10, 1)
  )
  coupled$binary <- 2L
  H4 <- matrix(0, 4, 4)
  H4[1:2, 1:2] <- H
  apart <- qp_problem(
    H4,
    c(-1, -1, 0.3, 0.5) * 1e-11,
    lower = c(-10, -10, -1, 0),
    upper = c(10, 10, 1, 1)
  )
  apart$binary <- 4L
  res <- lapply(list(coupled = coupled, apart = apart), solve_binary)
  raw <- solve_raw(apart)
  # x4's regularisation, delta = 2e-11 on its diagonal and -delta/2 in its
  # cost, scaled with the rest (daqp_view()).
  v <- daqp_view(apart)
  expect_identical(
    list(
      coupled = binary_diff(
        res$coupled,
        list(x = c(0.5, 0), value = -2.5e-12, ties = 1),
        coupled$lower,
        coupled$upper,
        2L,
        tol = 1e-12
      ),
      apart = binary_diff(
        res$apart,
        list(
          x = c(1 / 3, 1 / 3, -1, 0),
          value = -1e-11 / 3 - 0.3e-11,
          ties = 1
        ),
        apart$lower,
        apart$upper,
        4L,
        tol = 1e-12
      ),
      f_exp = c(attr(raw, "daqp")$f_exp, v$f_exp),
      kept = attr(raw, "daqp")$resolve_kept,
      reg = c(v$H[16] == 2e-11 * 2^36, v$f[4] == (0.5e-11 - 1e-11) * 2^36)
    ),
    list(
      coupled = character(),
      apart = character(),
      f_exp = c(36L, 36L),
      kept = TRUE,
      reg = c(TRUE, TRUE)
    )
  )
})
