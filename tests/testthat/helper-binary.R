# Binary constraints (D17): the brute-force oracle, by enumeration of the
# binaries, and random problems for it, for test-binary.R and test-limits.R.

# The optimum of a problem with binary bounds `binary` and binary rows
# `binary_rows` (indices), by enumeration: every assignment of each binary to
# one of its two sides, fixed as an equality, and the continuous problem that
# is left solved by `leaf(problem)`, which returns list(x, value) or NULL when
# it is infeasible. The best is list(x, value, ties), `ties` the assignments
# within `tol` of it (relative), or NULL when none is feasible.
enumerate_binaries <- function(
  problem,
  binary = integer(),
  binary_rows = integer(),
  leaf,
  tol = 1e-9
) {
  n <- length(problem$f)
  r <- if (is.null(problem$A)) 0L else nrow(problem$A)
  lower <- rep_len(if (is.null(problem$lower)) -Inf else problem$lower, n)
  upper <- rep_len(if (is.null(problem$upper)) Inf else problem$upper, n)
  bl <- rep_len(if (is.null(problem$bl)) -Inf else problem$bl, r)
  bu <- rep_len(if (is.null(problem$bu)) Inf else problem$bu, r)
  # A binary with neither bound takes 0 or 1 (D17).
  free <- binary[is.infinite(lower[binary]) & is.infinite(upper[binary])]
  lower[free] <- 0
  upper[free] <- 1
  k <- length(binary) + length(binary_rows)
  values <- numeric()
  best <- NULL
  for (code in seq_len(2^k) - 1) {
    pick <- bitwAnd(code, bitwShiftL(1L, seq_len(k) - 1L)) != 0
    leaf_problem <- problem
    lo <- lower
    up <- upper
    nb <- length(binary)
    lo[binary] <- up[binary] <- ifelse(
      pick[seq_len(nb)],
      upper[binary],
      lower[binary]
    )
    leaf_problem$lower <- lo
    leaf_problem$upper <- up
    if (length(binary_rows)) {
      l <- bl
      u <- bu
      l[binary_rows] <- u[binary_rows] <- ifelse(
        pick[nb + seq_along(binary_rows)],
        bu[binary_rows],
        bl[binary_rows]
      )
      leaf_problem$bl <- l
      leaf_problem$bu <- u
    }
    sol <- leaf(leaf_problem)
    if (is.null(sol)) {
      next
    }
    values <- c(values, sol$value)
    if (is.null(best) || sol$value < best$value) {
      best <- sol
    }
  }
  if (is.null(best)) {
    return(NULL)
  }
  best$ties <- sum(abs(values - best$value) <= tol * max(1, abs(best$value)))
  best
}

# A leaf with a positive definite H: quadprog::solve.QP(), on the problem in
# its terms (to_quadprog()); NULL when it calls the constraints inconsistent,
# and that error only: any other is the oracle failing, not an infeasible
# leaf (zuqp#70). Without quadprog the test is skipped.
quadprog_leaf <- function(problem) {
  skip_if_not_installed("quadprog")
  qp <- to_quadprog(problem)
  sol <- tryCatch(
    quadprog::solve.QP(qp$Dmat, qp$dvec, qp$Amat, qp$bvec, qp$meq),
    error = function(e) {
      msg <- "constraints are inconsistent, no solution!"
      if (!identical(conditionMessage(e), msg)) {
        stop(e)
      }
      NULL
    }
  )
  if (is.null(sol)) {
    return(NULL)
  }
  x <- sol$solution
  list(x = x, value = 0.5 * sum(x * (problem$H %*% x)) + sum(problem$f * x))
}

# A leaf with a singular H: qp_solve(), its answer kept only when its scaled
# KKT residuals, computed with none of zuqp's code (kkt_residuals()), show it
# optimal, which for a convex problem they do; "infeasible" is NULL. Any
# other outcome is an error, so the oracle never takes a leaf on trust.
kkt_leaf <- function(problem, tol = 1e-7) {
  res <- qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper
  )
  if (identical(res$status, "infeasible")) {
    return(NULL)
  }
  if (!isTRUE(res$success)) {
    stop("kkt_leaf: the leaf ended ", res$status)
  }
  k <- kkt_residuals(problem, res$x, res$duals)
  if (
    k$stationarity > tol || k$complementarity > tol || k$infeasibility > tol
  ) {
    stop("kkt_leaf: the leaf's KKT residuals are too large")
  }
  list(x = res$x, value = res$value)
}

# A leaf of an LP (H = NULL): its vertices enumerated (lp_vertex_optimum()).
lp_leaf <- function(problem) {
  lp_vertex_optimum(problem)
}

# A random mixed-integer QP: `n` variables, the first `nb` of them binary
# with sides {lower, upper} drawn apart (or {0, 1} when `zero_one`), the rest
# continuous in a box; `r` two-sided rows about a point that one assignment of
# the binaries meets (kept as `x0`), so it is feasible; H positive definite,
# or of rank `rank` when that is below n. Randomness is R's: call it under
# withr::local_seed().
random_miqp <- function(n, nb, r, rank = n, zero_one = FALSE) {
  M <- matrix(stats::rnorm(rank * n), rank)
  H <- crossprod(M) + if (rank >= n) diag(0.5, n) else 0
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  lower <- stats::runif(n, -2, -0.5)
  upper <- stats::runif(n, 0.5, 2)
  if (zero_one) {
    lower[seq_len(nb)] <- 0
    upper[seq_len(nb)] <- 1
  }
  x0 <- stats::runif(n, lower, upper)
  x0[seq_len(nb)] <- ifelse(stats::runif(nb) < 0.5, lower, upper)[seq_len(nb)]
  A <- matrix(stats::rnorm(r * n), r)
  at <- as.vector(A %*% x0)
  p <- qp_problem(
    H,
    5 * stats::rnorm(n),
    A = A,
    bl = at - stats::runif(r, 0.2, 2),
    bu = at + stats::runif(r, 0.2, 2),
    lower = lower,
    upper = upper
  )
  p$binary <- seq_len(nb)
  p$x0 <- x0
  p
}

# qp_solve() of a problem list with its binaries (`binary`, `binary_rows`).
solve_binary <- function(problem, settings = qp_settings()) {
  qp_solve(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    binary = problem[["binary"]],
    binary_rows = problem[["binary_rows"]],
    settings = settings
  )
}

# qp_model() of the same.
model_binary <- function(problem, settings = qp_settings()) {
  qp_model(
    problem$H,
    problem$f,
    A = problem$A,
    bl = problem$bl,
    bu = problem$bu,
    lower = problem$lower,
    upper = problem$upper,
    binary = problem[["binary"]],
    binary_rows = problem[["binary_rows"]],
    settings = settings
  )
}

# How a solve with binaries differs from the enumerated optimum `ora`, as
# text, character() when it agrees: a success, the value to `tol` relative,
# x to `x_tol` when the optimum is the only one, and every binary exactly on
# one of its sides (`lower`, `upper`, after the {0, 1} default).
binary_diff <- function(
  res,
  ora,
  lower,
  upper,
  binary,
  tol = 1e-8,
  x_tol = 1e-6
) {
  out <- character()
  if (!isTRUE(res$success)) {
    return(sprintf("status %s", res$status))
  }
  if (rel_err(res$value, ora$value) > tol) {
    out <- c(
      out,
      sprintf("value %.12g, enumerated %.12g", res$value, ora$value)
    )
  }
  if (ora$ties == 1 && rel_err(res$x, ora$x) > x_tol) {
    out <- c(out, sprintf("x off by %g", rel_err(res$x, ora$x)))
  }
  lower <- rep_len(lower, length(res$x))
  upper <- rep_len(upper, length(res$x))
  xb <- unname(res$x[binary])
  if (!all(xb == lower[binary] | xb == upper[binary])) {
    out <- c(out, "a binary off its sides")
  }
  out
}

# zuqp#35 and #37: branch and bound on DAQP's proximal path, whose incumbent
# is the optimum of a regularised problem. The oracles are enumeration with
# leaves worked out by hand or solved by quadprog, never kkt_leaf(), whose
# check is absolute at small scales.

# Klee and Minty's cube for n = 3 (klee_minty() in helper-small-costs.R)
# with x1 binary in {0, 1}: its costs times `s`, the last row's side `b3`,
# and `H` one of diag(0, 1, 0) (zuqp#35's), diag(1, 0, 0) or NULL. With
# `box`, x3 is bounded by b3 too (zuqp#37). b3 is at least 8.
km_binary <- function(H, s = 1, b3 = 125, box = FALSE) {
  km <- klee_minty(3)$p
  p <- qp_problem(
    H,
    km$f * s,
    A = km$A,
    bl = km$bl,
    bu = c(5, 25, b3),
    lower = 0,
    upper = c(1, Inf, if (box) b3 else Inf)
  )
  p$binary <- 1L
  p
}

# km_binary()'s leaves, worked out by hand. With x1 fixed, the cost of x3 is
# the larger, so the last row is tight, x3 = b3 - 8 x1 - 4 x2, and the
# objective is -s (b3 - 4 x1 - 2 x2), plus x2^2 / 2 or x1^2 / 2 from H: it
# increases with x2 for any s > 0, so x2 = 0. The leaf of x1 = 0 is
# (0, 0, b3), value -s b3; that of x1 = 1 is (1, 0, b3 - 8), value
# -s (b3 - 4), plus 1/2 with H = diag(1, 0, 0). Each is the only optimum of
# its leaf, and x1 = 0 is the problem's, by 4 s (less 1/2 with diag(1, 0,
# 0)). `problem` is the leaf, as enumerate_binaries() passes it.
km_leaf <- function(problem) {
  x1 <- problem$lower[1]
  x <- c(x1, 0, problem$bu[3] - 8 * x1)
  h11 <- if (is.null(problem$H)) 0 else problem$H[1, 1]
  list(x = x, value = sum(problem$f * x) + h11 * x1^2 / 2)
}

# A random MIQP whose binaries are indicators with no curvature: the rows
# and columns of H of random_miqp(zero_one = TRUE)'s binaries zeroed, so that
# H's null space is theirs, and the costs times `s`. The continuous block of
# H stays positive definite.
indicator_miqp <- function(n, nb, r, s = 1) {
  p <- random_miqp(n = n, nb = nb, r = r, zero_one = TRUE)
  p$H[seq_len(nb), ] <- 0
  p$H[, seq_len(nb)] <- 0
  p$f <- p$f * s
  p
}

# A leaf of indicator_miqp(): quadprog on H plus 1 on the diagonal of each
# fixed variable, which with the variable fixed adds only a constant, and
# the value of the problem as given.
indicator_leaf <- function(problem) {
  q <- problem
  fixed <- q$lower == q$upper
  diag(q$H)[fixed] <- diag(q$H)[fixed] + 1
  sol <- quadprog_leaf(q)
  if (is.null(sol)) {
    return(NULL)
  }
  x <- sol$x
  list(x = x, value = 0.5 * sum(x * (problem$H %*% x)) + sum(problem$f * x))
}

# How a success of a solve with binaries is wrong, as text: character() for
# a result without success, which claims nothing, and for a right one. Right
# is binary_diff()'s test with the value relative to the optimum's own size
# (`tol`), not to 1, so that small costs are compared in their own units,
# and every bound and row met to `primal_tol` relative to the problem's
# sides (kkt_residuals()).
wrong_success <- function(
  res,
  ora,
  problem,
  tol = 1e-8,
  x_tol = 1e-6,
  primal_tol = 1e-7
) {
  if (!isTRUE(res$success)) {
    return(character())
  }
  if (is.null(ora)) {
    return("a success where no assignment is feasible")
  }
  n <- length(res$x)
  lower <- rep_len(if (is.null(problem$lower)) -Inf else problem$lower, n)
  upper <- rep_len(if (is.null(problem$upper)) Inf else problem$upper, n)
  binary <- problem[["binary"]]
  free <- binary[is.infinite(lower[binary]) & is.infinite(upper[binary])]
  lower[free] <- 0
  upper[free] <- 1
  out <- binary_diff(res, ora, lower, upper, binary, tol = Inf, x_tol = x_tol)
  if (!isTRUE(abs(res$value - ora$value) <= tol * abs(ora$value))) {
    out <- c(
      out,
      sprintf("value %.12g, enumerated %.12g", res$value, ora$value)
    )
  }
  r <- if (is.null(problem$A)) 0L else nrow(problem$A)
  k <- kkt_residuals(problem, res$x, rep(0, n + r))
  if (!isTRUE(k$infeasibility <= primal_tol)) {
    out <- c(out, sprintf("infeasibility %g", k$infeasibility))
  }
  out
}

# zuqp#40: two MIQPs of the expert's sweep (300 random_miqp() problems with
# a rank-deficient H, costs times 1, 1e-3 and 1e-6, set.seed(43); the
# generator is .agents/plans/fix-35/cal-sweep.R on branch fix-35-notes),
# cases 194 and 68, both at costs times 1e-6. DAQP's branch and bound ends
# on the proximal path, and on main at 896a383 the re-solve of its
# incumbent's leaf returns a wrong point as a success: 194's binaries are
# right and its leaf 16% off; 68's binaries are wrong, and its leaf is off
# too. The data are the generated problems to 17 digits. `optimum` is the
# enumerated optimum, each leaf solved offline on 2026-12-28 by HiGHS (R
# package highs 1.14.0.2) with feasibility tolerances 1e-10 and
# qp_regularization_value 1e-12; on the best leaf the relative
# stationarity from HiGHS's duals is 4.2e-13 or less. HiGHS's default
# regularisation, 1e-7, moves 68's optimum by 9%. It agrees with an
# enumeration of each leaf's active sets that uses no solver (each KKT
# system solved, kept when feasible and of the right signs), which finds
# one KKT point per leaf, x to 1e-9 and the value to 3e-10 relative.
# fmt: skip
inaccurate_leaf_cases <- function() {
  list(
    j194 = list(
      problem = list(
        H = matrix(c(
          2.8254237672708893, 1.173307802495156, -1.130741655964536,
          0.25604638182926731, -1.77528800543383, -2.0996828473502247,
          1.4760500517877235, 1.5037364204607375, 1.173307802495156,
          5.8132607240779359, -0.26107539201635394, 6.2265895384102423,
          -3.777396079902303, 0.79116229331583454, -0.74328026981541784,
          5.3100625070254566, -1.130741655964536, -0.26107539201635394,
          1.1898972801210084, -0.60407580234692082, 0.71109670188944363,
          2.5701039551745053, -1.6006889190280353, -1.8957589713199305,
          0.25604638182926731, 6.2265895384102423, -0.60407580234692082,
          7.998179030547508, -3.6196953463449359, -0.31888833512599069,
          -1.045611476596588, 7.4138078165995127, -1.77528800543383,
          -3.777396079902303, 0.71109670188944363, -3.6196953463449359,
          2.9999637976855724, 0.35503364644524332, -0.80192095269328945,
          -3.5374358475132599, -2.0996828473502247, 0.79116229331583454,
          2.5701039551745053, -0.31888833512599069, 0.35503364644524332,
          6.5206390724269552, -2.6113030373920534, -3.7485451461982402,
          1.4760500517877235, -0.74328026981541784, -1.6006889190280353,
          -1.045611476596588, -0.80192095269328945, -2.6113030373920534,
          4.2387664449106639, 0.29947814643735465, 1.5037364204607375,
          5.3100625070254566, -1.8957589713199305, 7.4138078165995127,
          -3.5374358475132599, -3.7485451461982402, 0.29947814643735465,
          8.7282292970673829
        ), 8),
        f = c(
          -1.8423294472261378e-06, 1.0033413498593403e-06,
          6.7798308078387713e-06, -3.447181203803514e-06,
          -1.9654388325875903e-06, 4.7298363949814457e-06,
          -3.472354329913964e-06, -6.3937499232185754e-06
        ),
        A = matrix(c(
          -0.54240012053311704, -0.0018586966107987553, -0.65975389779681559,
          -0.89494337385140776, 0.31733572564685247, -1.5726635912271898,
          -2.3193531665443539, -0.2295291077626665, 0.77289539115889316,
          -1.1343694438128689, -1.3047538589770225, 0.85027818044733139,
          0.58754790235933163, -1.2993269587652829, 0.057510634391339924,
          -0.55841167335303521
        ), 2),
        bl = c(
          -0.40203003352744071, 0.23699254901656297
        ),
        bu = c(
          1.9924892162414871, 3.0701966527900231
        ),
        lower = c(
          -0.82571045972872525, -0.58115471142809838, -1.7925694425357506,
          -1.4587176950881258, -1.320278454804793, -1.2630106125725433,
          -0.84352421783842146, -0.86966911586932838
        ),
        upper = c(
          1.8091242276132107, 1.8270342490868643, 1.9646997111849487,
          1.5774113874649629, 0.61449480382725596, 1.3516558927949518,
          1.6652769477805123, 0.72415368468500674
        ),
        binary = 1:3
      ),
      optimum = list(
        x = c(
          -0.82571045972872525, 1.8270342490868643, -1.7925694425357506,
          -1.3057235547187129, 0.61449480382725596, 0.031154395556638303,
          -0.25719997915687232, 0.021727258249672886
        ),
        value = -4.6040842582839576e-06,
        ties = 1
      )
    ),
    j68 = list(
      problem = list(
        H = matrix(c(
          3.3010257887421544, -0.61485509438998653, -0.046898849714511935,
          -1.4152228013073995, 1.1605226443027195, -0.94286027901873881,
          3.5294954853617782, -0.61485509438998653, 0.55132162277466068,
          0.70163912377213478, 1.5151904514263019, -0.30859994482424874,
          1.3883693057350301, -0.63499702608124708, -0.046898849714511935,
          0.70163912377213478, 1.1327765763766124, 2.0993869549739004,
          -0.16013072658958491, 1.8506152136607787, 0.073587707313466907,
          -1.4152228013073995, 1.5151904514263019, 2.0993869549739004,
          4.4604193723107803, -0.7538786622641539, 3.6324632627562399,
          -1.1977057543626746, 1.1605226443027195, -0.30859994482424874,
          -0.16013072658958491, -0.7538786622641539, 0.42783339523031944,
          -0.59600406266936412, 1.2441201246552311, -0.94286027901873881,
          1.3883693057350301, 1.8506152136607787, 3.6324632627562399,
          -0.59600406266936412, 3.864132328747627, -1.1777145292201501,
          3.5294954853617782, -0.63499702608124708, 0.073587707313466907,
          -1.1977057543626746, 1.2441201246552311, -1.1777145292201501,
          4.0109820747639189
        ), 7),
        f = c(
          3.3965702633349533e-06, 6.3913788662707178e-07,
          6.0463106231122184e-07, -1.299518951470266e-06,
          3.2534719746182422e-06, -3.9721457290592311e-06,
          9.369732312990897e-06
        ),
        A = matrix(c(
          -0.52067125676809367, -0.87063276342248608, 1.0422143277824636,
          -0.3249215311127604, -0.44924733622361473, -1.3967253716669741,
          0.73017282920269466, 1.6547120897096854, -0.44775585478716468,
          -1.2641627627329568, 0.1517108827491091, -0.31357288205162925,
          1.6170184415968383, -0.61467505041943105
        ), 2),
        bl = c(
          -0.37767276564808783, 0.625150323269557
        ),
        bu = c(
          2.2821892072799592, 3.7311707325108756
        ),
        lower = c(
          -0.51180790062062442, -0.95687235915102065, -1.711203794577159,
          -1.1779473924543709, -1.4078438263386488, -1.9330278235720471,
          -1.4313546117627993
        ),
        upper = c(
          1.0177023303695023, 1.0541403651004657, 1.5861098492750898,
          1.3528241142630577, 0.8867256793892011, 1.8213413316989318,
          1.0771589351352304
        ),
        binary = 1:2
      ),
      optimum = list(
        x = c(
          1.0177023303695023, 1.0541403651004657, -1.5151800140586027,
          0.55013107349620038, -1.4078438263386488, -0.18617604425712919,
          -0.15456332549754878
        ),
        value = -2.7896564167134466e-06,
        ties = 1
      )
    )
  )
}

# zuqp#40: case 238 of the same sweep (set.seed(43), costs times 1e-3),
# with three binaries x1 to x3 whose sides are their bounds. On main at
# 4bb950c DAQP's incumbent, the leaf of the upper sides, is re-solved and
# passes, and is reported with success: 0.86% worse than the optimum, the
# leaf one flip away (x2 at its lower side). The data are the generated
# problem to 17 digits. `optimum` is the enumerated optimum, every leaf
# certified in base R by certified_leaf() (helper-small-costs.R) on
# 2026-12-28: of the eight leaves, the best is -0.0026692338427013493 and
# the incumbent's -0.0026463376016320102.
# fmt: skip
flip_case_238 <- function() {
  list(
    problem = list(
      H = matrix(c(
        0.42149166941777932, 0.45902659562233089, -0.32566189227008352,
        -0.31238201457843345, -0.82065566623904262, 0.15437789340670599,
        -0.48032955458246684, 0.45902659562233089, 1.8210363337632989,
        -1.6654285585609769, -1.9816965200952672, -1.539069114295387,
        0.39619234246058754, -0.47475204429970597, -0.32566189227008352,
        -1.6654285585609769, 3.4121707022343357, 1.8603798569431214,
        0.97674674526771244, -0.16827497719199527, 1.8852265928920764,
        -0.31238201457843345, -1.9816965200952672, 1.8603798569431214,
        2.27111214013124, 1.4115710329996249, -0.39870029602979667,
        0.28785382244200797, -0.82065566623904262, -1.539069114295387,
        0.97674674526771244, 1.4115710329996249, 1.9606755467980499,
        -0.44034469210954658, 0.66167840180916326, 0.15437789340670599,
        0.39619234246058754, -0.16827497719199527, -0.39870029602979667,
        -0.44034469210954658, 0.11281081002698995, -0.018701681009494271,
        -0.48032955458246684, -0.47475204429970597, 1.8852265928920764,
        0.28785382244200797, 0.66167840180916326, -0.018701681009494271,
        1.8609739103944731
      ), 7, 7),
      f = c(
        0.0023316191488045976, -0.0067213590471742104,
        -0.0036838536611541839, 0.0042266903656691529,
        -0.0021351900664689752, -0.0012175646195805288,
        -0.0017272405898349761
      ),
      A = matrix(c(
        -0.99821877558530037, 0.48854047876629914, -1.4023075746059759,
        -0.96163718520915487, 1.3332317432504828, -0.31293192729447628,
        0.93746511692401202, -0.76007769874411835, 0.86615637884213548,
        -0.98364529956379532, -0.57840018649518987, -0.10130292290470047,
        -0.36981380908924694, -0.073327741090394624
      ), 2, 7),
      bl = c(-2.2593643179664715, -1.1124423722990926),
      bu = c(0.76010357970014653, 2.5742674004963462),
      lower = c(
        -1.373777950881049, -1.1208336274139583, -1.3379389344481751,
        -1.9353903953451663, -1.9517213518265635, -0.71309535077307373,
        -1.7900721431942657
      ),
      upper = c(
        0.87400226853787899, 0.50145939306821674, 0.89932086179032922,
        0.72505613625980914, 0.92332610057201236, 1.0786986463936046,
        1.0959512999979779
      ),
      binary = 1:3
    ),
    optimum = list(
      x = c(
        0.87400226853787821, -1.1208336274139588, 0.89932086179032755,
        -1.8858813735129218, 0.92332610057201492, 0.93024694603395908,
        -0.99523234867601362
      ),
      value = -0.0026692338427013493
    )
  )
}

# The expert sweep's case 57 (set.seed(43), the 57th random_miqp() of
# zuqp#40's sweep, costs times 1), hard-coded to 17 digits: three binaries
# and a rank-deficient H. Its incumbent is the optimum, and of the two
# leaves one flip away that its bound leaves open, one stops on the
# proximal path with a KKT residual between 1e-8 and 1e-4 at a value far
# worse than the incumbent's (zuqp#57).
flip_case_57 <- function() {
  p <- list(
    H = matrix(
      c(
        10.619336562186609,
        0.44869544200997025,
        -0.19939322579286875,
        -4.0405520769527881,
        -4.3463005072904286,
        -2.5739981605817883,
        0.44869544200997025,
        0.80028449372977717,
        -0.95512308420751946,
        0.46887079269818283,
        -0.53267713756197188,
        0.74074654476389834,
        -0.19939322579286875,
        -0.95512308420751946,
        2.2543091751059303,
        0.57006046497721996,
        1.3816459738232889,
        -1.540174664351569,
        -4.0405520769527881,
        0.46887079269818283,
        0.57006046497721996,
        4.8956004503820623,
        2.4581562219502602,
        0.13842564564885293,
        -4.3463005072904286,
        -0.53267713756197188,
        1.3816459738232889,
        2.4581562219502602,
        2.6380559722145751,
        0.14809340222872983,
        -2.5739981605817883,
        0.74074654476389834,
        -1.540174664351569,
        0.13842564564885293,
        0.14809340222872983,
        3.0580076013444217
      ),
      6,
      6
    ),
    f = c(
      -7.9090116452824795,
      -1.7836342753766732,
      -4.07413272741901,
      3.9736889594736824,
      4.1723921519899685,
      1.5870640660910276
    ),
    A = matrix(
      c(
        0.11287534207411422,
        0.49465971296968941,
        1.7652169811706957,
        -1.7772805988130025,
        0.7561633898777802,
        0.63193597829726977,
        -0.17097566384585422,
        0.12655557282714772,
        -1.7310212948884247,
        -0.62381450261596516,
        -1.225064493549904,
        1.0764544486009282
      ),
      2,
      6
    ),
    bl = c(-5.0278479486537568, 1.9116916760063443),
    bu = c(-2.7537847322245526, 4.717756549847004),
    lower = c(
      -1.0337180710630491,
      -1.7828388537745923,
      -1.5334423918975517,
      -1.1751022574026138,
      -0.95912460132967681,
      -1.3430260064778849
    ),
    upper = c(
      0.63704378751572222,
      1.3411255311220884,
      1.7012740287464112,
      1.5027159990277141,
      1.5266114509431645,
      1.5471163940383121
    )
  )
  p$binary <- 1:3
  p
}
