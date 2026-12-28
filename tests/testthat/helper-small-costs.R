# LPs with known optima, for test-small-costs.R (D23, zuqp#31): DAQP stops
# its proximal iterations on an absolute test, so these come back "optimal"
# at the wrong point once their costs are small. Each case is list(p, x,
# duals, value): the problem (qp_problem()), its unique optimum, the duals in
# zuqp's order and signs (bounds then rows, D16), and the optimal value, all
# worked out from the KKT conditions with none of zuqp's code.

# Klee and Minty's cube in n dimensions, as the minimum of -c'x: c_j =
# 2^(n - j), rows 2 sum_{j < i} 2^(i - j) x_j + x_i <= 5^i, x >= 0. The
# optimum is x = (0, ..., 0, 5^n), with only the last row active (dual 1) and
# the bounds of x_1 to x_{n-1} (duals -2^(n - j), from c_j = 2 * 2^(n - j) -
# dual).
klee_minty <- function(n) {
  A <- matrix(0, n, n)
  for (i in seq_len(n)) {
    for (j in seq_len(i - 1)) {
      A[i, j] <- 2^(i - j + 1)
    }
    A[i, i] <- 1
  }
  list(
    p = qp_problem(
      NULL,
      -2^(n - seq_len(n)),
      A = A,
      bl = -Inf,
      bu = 5^seq_len(n),
      lower = 0
    ),
    x = c(rep(0, n - 1), 5^n),
    duals = c(-2^(n - seq_len(n - 1)), 0, rep(0, n - 1), 1),
    value = -5^n
  )
}

# Chvatal's first example (Linear Programming, ch. 2): max 5 x1 + 4 x2 + 3 x3
# s.t. 2 x1 + 3 x2 + x3 <= 5, 4 x1 + x2 + 2 x3 <= 11, 3 x1 + 4 x2 + 2 x3 <= 8,
# x >= 0. x = (2, 0, 1), 13; rows 1 and 3 active with duals 1 and 1, and the
# bound of x2 with -3 (4 = 3 + 4 - 3).
chvatal <- function() {
  list(
    p = qp_problem(
      NULL,
      -c(5, 4, 3),
      A = rbind(c(2, 3, 1), c(4, 1, 2), c(3, 4, 2)),
      bl = -Inf,
      bu = c(5, 11, 8),
      lower = 0
    ),
    x = c(2, 0, 1),
    duals = c(0, -3, 0, 1, 0, 1),
    value = -13
  )
}

# Hillier and Lieberman's Wyndor Glass: max 3 x1 + 5 x2 s.t. x1 <= 4,
# 2 x2 <= 12, 3 x1 + 2 x2 <= 18, x >= 0. x = (2, 6), 36; rows 2 and 3 active
# with duals 1.5 and 1.
wyndor <- function() {
  list(
    p = qp_problem(
      NULL,
      -c(3, 5),
      A = rbind(c(1, 0), c(0, 2), c(3, 2)),
      bl = -Inf,
      bu = c(4, 12, 18),
      lower = 0
    ),
    x = c(2, 6),
    duals = c(0, 0, 0, 1.5, 1),
    value = -36
  )
}

# A random LP with a planted optimum, the expert's sweep of zuqp#31 in R:
# n = 4 to 20 variables in [0, 100], mr >= n rows A x <= bu with A uniform
# in [-1, 1]; x* has k positive entries, and the first k rows are active at
# x* with duals in [0.1, 1.1], the bounds of the other n - k variables with
# duals in [-1.1, -0.1]; f is what makes them a KKT point. n active
# constraints, independent with probability 1, and strict complementarity
# make the optimum unique. Drawn under its own seed, as the sweep was.
planted_lp <- function(seed) {
  withr::local_seed(seed)
  n <- 4 + seed %% 17
  mr <- n + seed %% 7
  k <- 1 + seed %% n
  A <- matrix(2 * stats::runif(mr * n) - 1, mr, n, byrow = TRUE)
  x <- c(1 + 9 * stats::runif(k), rep(0, n - k))
  bu <- as.vector(A %*% x) + c(rep(0, k), 0.5 + 1.5 * stats::runif(mr - k))
  lam_r <- c(0.1 + stats::runif(k), rep(0, mr - k))
  lam_b <- c(rep(0, k), -(0.1 + stats::runif(n - k)))
  f <- -(lam_b + as.vector(crossprod(A, lam_r)))
  list(
    p = qp_problem(NULL, f, A = A, bl = -Inf, bu = bu, lower = 0, upper = 100),
    x = x,
    duals = c(lam_b, lam_r),
    value = sum(f * x)
  )
}

# The case with its costs times s: x stays, the duals and value scale.
scaled_case <- function(case, s) {
  case$p$f <- s * case$p$f
  case$duals <- s * case$duals
  case$value <- s * case$value
  case
}

# How `res`, a solve of scaled_case(case, s), differs from the case's
# optimum, as text, character() when it agrees. Each is compared in the
# case's units, so that a small s does not make the comparison small: an
# optimal status, x to `tol` relative (rel_err()), the duals over s to
# `dual_tol` relative to the largest, the value over s to `tol`; and the KKT
# residuals
# (kkt_residuals()) of x and the duals over s on the unscaled problem, to
# `tol`, whose complementarity is Inf for a dual of the wrong sign.
small_cost_diff <- function(case, res, s, tol = 1e-9, dual_tol = tol) {
  if (!identical(res$status, "optimal") || !isTRUE(res$success)) {
    return(sprintf("status %s", res$status))
  }
  y <- res$duals / s
  k <- kkt_residuals(case$p, res$x, y)
  out <- c(
    if (rel_err(res$x, case$x) > tol) {
      sprintf("x off by %g", rel_err(res$x, case$x))
    },
    if (max(abs(y - case$duals)) > dual_tol * max(1, abs(case$duals))) {
      sprintf("duals off by %g", max(abs(y - case$duals)))
    },
    if (abs(res$value / s - case$value) > tol * max(1, abs(case$value))) {
      sprintf("value %g, not %g", res$value / s, case$value)
    },
    if (k$stationarity > tol || k$complementarity > tol) {
      sprintf(
        "KKT: stationarity %g, complementarity %g",
        k$stationarity,
        k$complementarity
      )
    },
    if (k$infeasibility > 1e-6) {
      sprintf("KKT: infeasibility %g", k$infeasibility)
    }
  )
  if (is.null(out)) character() else out
}

# zuqp#42: three continuous QPs of the expert's S1 sweep (300 random_miqp()
# problems, set.seed(43), n from 4 to 8, H of rank 1 to n - 1, two rows, the
# binaries dropped and f times 1, 1e-3 or 1e-6 in turn; the generator is
# gen_S1() in the expert's lib42.R), cases 17, 44 and 239, all at costs
# times 1e-6. H is singular, so DAQP takes the proximal path, and with its
# automatic eta (1e-6, absolute) it stopped on main at a28178b with exit
# flag 1 at points 356%, 99% and 0.11% of the value off, each a success:
# D23's check passed them at rho 1.8e-7, 7.3e-6 and 4.2e-9. The data are
# the problems to 17 digits, as R reads them. `optimum` was certified
# offline on 2026-12-28 without a solver: the KKT system of its active set
# (`active`, per bound then row: 0 free, 1 at its lower side, 2 at its
# upper) solved by SVD, its residual within 1e-12 of its terms, x feasible
# to 1e-12 and each multiplier (`mu`, in the order of the active
# constraints) of its side's sign to 1e-10 of max|f|.
# active_set_certificate() checks it again.
# fmt: skip
s1_small_cost_cases <- function() {
  list(
    j17 = list(
      problem = list(
      H = matrix(c(
        0.13187763989131832, 0.097483759263974845, -0.61865406762665287,
        0.37200007601600049, -0.30156010439954195, 0.30050940505304019,
        0.100760418258436, -0.49232442698944912, 0.097483759263974845,
        1.1855390849566674, -0.14090444395843826, -0.878531869546193,
        -0.4642570272473136, 0.37486173178002286, 1.0685628448548774,
        1.3022583372886056, -0.61865406762665287, -0.14090444395843826,
        3.2424709578869142, -2.5226082867504127, 0.67710475031314599,
        -1.8582783304929555, -0.54149716667112746, 2.8997412935818248,
        0.37200007601600049, -0.878531869546193, -2.5226082867504127,
        3.0521250509496083, 0.60097798491953003, 1.5730939799737498,
        -0.11460893757123976, -3.3245040177907428, -0.30156010439954195,
        -0.4642570272473136, 0.67710475031314599, 0.60097798491953003,
        2.5292419892394782, 0.59413131834858057, 0.49272016498142879,
        0.45276325949433904, 0.30050940505304019, 0.37486173178002286,
        -1.8582783304929555, 1.5730939799737498, 0.59413131834858057,
        1.6723062858114079, 1.0561759348307791, -1.1226730059817469,
        0.100760418258436, 1.0685628448548774, -0.54149716667112746,
        -0.11460893757123976, 0.49272016498142879, 1.0561759348307791,
        1.4573489485689373, 0.94758680889618019, -0.49232442698944912,
        1.3022583372886056, 2.8997412935818248, -3.3245040177907428,
        0.45276325949433904, -1.1226730059817469, 0.94758680889618019,
        4.3855982145476125
      ), 8),
      f = c(
        -3.773189368409109e-06, -2.9699268032756051e-06, -8.1667671872668871e-07,
        4.9154648094936266e-06, 1.2045790093062294e-06, 1.7983000306057614e-06,
        -1.8157650340308721e-06, 2.6933265777059785e-06
      ),
      A = matrix(c(
        -1.7269174972291372, -1.6079193700767502, 0.55292299506060583,
        -1.2387054015204657, -0.93874540329533684, 0.89128869922962117,
        -0.55779050243531747, 0.22843844040638189, 0.66919773069354571,
        1.324556460825721, -0.086131406888372231, 2.1683545066615291,
        -0.49048174914350118, -0.30867754937624003, 0.59107556638353187,
        -0.72521992264607216
      ), 2),
      bl = c(
        1.9337650675769005, 4.7728983126528028
      ),
      bu = c(
        3.8123476414452342, 6.3690436067006946
      ),
      lower = c(
        -1.9311952583957464, -1.2821329869329927, -1.8624452708754689,
        -0.68178351270034909, -0.58562430401798338, -0.51940705417655408,
        -1.7189533519558609, -0.87530940363649279
      ),
      upper = c(
        1.6420144406147299, 1.2663159804651514, 0.68387421988882124,
        1.118241744232364, 1.3062620861455798, 0.93832054582890123,
        1.7911875062854961, 0.8800032592844218
      )
      ),
      optimum = list(
      active = c(0L, 0L, 0L, 1L, 0L, 2L, 0L, 1L, 1L, 1L),
      x = c(
        -1.4763833916226323, 0.33784144281100453, 0.54510956907234998,
        -0.68178351270034943, -0.1506325854562168, 0.93832054582890123,
        -0.056668861486631972, -0.87530940363649234
      ),
      mu = c(
        -2.9254710751762464e-06, 3.2528769876482126e-06, -7.1398692965042426e-06,
        -4.5069333850973305e-07, -2.1888224942611595e-06
      ),
      value = 2.2186552238204407e-08
      )
    ),
    j44 = list(
      problem = list(
      H = matrix(c(
        11.329979313012917, 3.8049738520666305, 0.0027780370921236803,
        3.4247567727042938, 0.063809370448407954, -5.0887056399997821,
        -4.9386307415033546, 3.8049738520666305, 2.3588940510135705,
        -1.0092645864674945, 1.0405271817942894, -0.21761510351155916,
        -1.9330110530208096, -2.2805752407065185, 0.0027780370921236803,
        -1.0092645864674945, 4.4562833562714879, 0.49922532089482879,
        -0.54868865916976373, -0.30590017621521493, -1.497562517968146,
        3.4247567727042938, 1.0405271817942894, 0.49922532089482879,
        2.6073909578023868, -0.10457692460475548, -1.1535864969246159,
        -1.426342762838803, 0.063809370448407954, -0.21761510351155916,
        -0.54868865916976373, -0.10457692460475548, 4.3001776107627796,
        0.43995968347512726, 1.1888158999051954, -5.0887056399997821,
        -1.9330110530208096, -0.30590017621521493, -1.1535864969246159,
        0.43995968347512726, 6.2316239821710848, 3.3502235015485473,
        -4.9386307415033546, -2.2805752407065185, -1.497562517968146,
        -1.426342762838803, 1.1888158999051954, 3.3502235015485473,
        3.9671679458117528
      ), 7),
      f = c(
        -9.5720474602640691e-06, 7.5541273913783122e-06, -3.40295945744733e-06,
        -4.1925814523126297e-07, -2.835234407949774e-07, 1.29598430426128e-05,
        -3.7608081277817009e-06
      ),
      A = matrix(c(
        0.67368261830581044, -0.27606341292539172, 1.8089682669421352,
        1.743041272108262, 1.0639923076883353, 0.81257403026322572,
        -1.037231460343006, 0.12090021904569082, -0.96186488762392519,
        0.75704524669252338, 0.030848046155742027, 1.4851563157031151,
        0.1454892166206071, 0.65999048603425114
      ), 2),
      bl = c(
        -0.41785014623181221, -1.7734164698986721
      ),
      bu = c(
        1.8184069862834993, 1.1444226027926043
      ),
      lower = c(
        -1.6837871194584295, -0.95881755405571323, -0.9231513843405994,
        -1.2439371413784102, -1.7700271465582773, -0.68002798804081976,
        -1.8021584071684629
      ),
      upper = c(
        0.92097549571190029, 1.0399659448303282, 0.79784495010972012,
        1.4970157010247933, 1.3310443860245869, 1.8537052400643008,
        1.6219453187659385
      )
      ),
      optimum = list(
      active = c(0L, 0L, 0L, 0L, 0L, 0L, 0L, 0L, 2L),
      x = c(
        0.027922761475673217, 0.46401775305343196, 0.25203430585321657,
        -0.054307016705943907, -0.065272462932685738, -0.07253062559314051,
        0.45793339523003734
      ),
      mu = c(
        2.1007976687997701e-07
      ),
      value = -2.4051078197178555e-07
      )
    ),
    j239 = list(
      problem = list(
      H = matrix(c(
        0.69533115668547762, -0.54907213680624212, -0.1361493442913019,
        0.86080173281581451, 0.70270248918266109, -0.66726472329080078,
        -0.11536507082503966, -0.54907213680624212, 4.3478948081787987,
        3.4588748978119312, -1.8700054018962309, 0.54036805998542381,
        1.0589797200375539, 2.9204677274814879, -0.1361493442913019,
        3.4588748978119312, 2.8960327669147059, -1.1876345993103934,
        0.80014898690309988, 0.58620236557502825, 2.4450411084837551,
        0.86080173281581451, -1.8700054018962309, -1.1876345993103934,
        1.4275877257748644, 0.53687943905912461, -0.98784860049520395,
        -1.0031756483562702, 0.70270248918266109, 0.54036805998542381,
        0.80014898690309988, 0.53687943905912461, 1.0166158284854312,
        -0.52546044475850939, 0.67509478101129339, -0.66726472329080078,
        1.0589797200375539, 0.58620236557502825, -0.98784860049520395,
        -0.52546044475850939, 0.7126551292533686, 0.49530264448431693,
        -0.11536507082503966, 2.9204677274814879, 2.4450411084837551,
        -1.0031756483562702, 0.67509478101129339, 0.49530264448431693,
        2.0642814627784478
      ), 7),
      f = c(
        2.2150257777112055e-06, -6.8530305608490262e-06, -3.4662805376529508e-06,
        1.6128932586030364e-06, 7.481156496202436e-06, 7.8317362283392439e-06,
        -4.2961488826981283e-06
      ),
      A = matrix(c(
        3.419741755858249, -0.63649908741231365, -0.78554768103087325,
        0.3018028574305644, 0.66358747867511481, 0.1271584504318144,
        0.19381633893897532, 0.14478933841783539, 0.58703035219806321,
        1.0211637094831847, -0.7508528433887518, -0.38508538128987962,
        1.3746200695650519, 0.70299986297165662
      ), 2),
      bl = c(
        0.046243366276941256, -2.568722981043885
      ),
      bu = c(
        2.3553588057440735, -1.7820786736596177
      ),
      lower = c(
        -1.4587541514774784, -0.73647001618519425, -1.82084344944451,
        -1.7434264608891681, -1.4686669436050579, -1.0120627613505349,
        -1.2340492417570204
      ),
      upper = c(
        1.3722493204986677, 0.71548597398214042, 1.1026665759272871,
        1.4905025288462641, 0.84140776807907969, 1.9654497560113668,
        0.85245635942555964
      )
      ),
      optimum = list(
      active = c(0L, 2L, 0L, 0L, 1L, 1L, 0L, 1L, 2L),
      x = c(
        0.4509736991679073, 0.71548597398214175, 0.9359029634571393,
        0.50338255349899408, -1.4686669436050588, -1.0120627613505351,
        -1.1278005395861599
      ),
      mu = c(
        2.0382632155133474e-06, -1.0127164926786603e-05, -8.1028847713248252e-06,
        -1.2369840509800864e-08, 2.3158210818488257e-06
      ),
      value = -2.0404863623832194e-05
      )
    )
  )
}

# Whether case$optimum is a KKT point of case$problem, as text, character()
# when it is: on its active set, H x + f + E' mu is 0 to `tol` of the
# largest term it sums, every active side is met and every other bound and
# row too, to `tol` relative to the side and 1, each multiplier has its
# side's sign (at most 0 at a lower side, at least 0 at an upper one) to
# `sign_tol` of max|f|, but for an equality (its two sides the same, a fixed
# binary among them), whose multiplier has either sign, and `value` is the
# objective at x, to 1e-12 of its terms. For a convex
# problem a KKT point is optimal, so this certifies the optimum with none
# of zuqp's code and no solver.
active_set_certificate <- function(case, tol = 1e-12, sign_tol = 1e-10) {
  p <- case$problem
  o <- case$optimum
  n <- length(p$f)
  lo <- c(rep_len(p$lower, n), p$bl)
  up <- c(rep_len(p$upper, n), p$bu)
  M <- rbind(diag(n), p$A)
  on <- which(o$active > 0)
  side <- ifelse(o$active[on] == 1, lo[on], up[on])
  signed <- lo[on] != up[on]
  E <- M[on, , drop = FALSE]
  g <- as.vector(p$H %*% o$x) + p$f + as.vector(crossprod(E, o$mu))
  terms <- max(abs(sweep(p$H, 2, o$x, `*`)), abs(p$f), abs(E * o$mu))
  v <- as.vector(M %*% o$x)
  slack <- tol * pmax(1, abs(c(lo, up)[is.finite(c(lo, up))]))
  value <- sum(p$f * o$x) + 0.5 * sum(o$x * (p$H %*% o$x))
  # The value's own scale: rounding in it is relative to its terms.
  scale <- sum(abs(p$f * o$x)) + 0.5 * sum(abs(p$H * outer(o$x, o$x)))
  out <- c(
    if (max(abs(g)) > tol * terms) {
      sprintf("stationarity %g", max(abs(g)) / terms)
    },
    if (any(abs(v[on] - side) > tol * pmax(1, abs(side)))) {
      "an active side missed"
    },
    if (any(v < lo - max(slack) | v > up + max(slack))) "infeasible",
    if (
      any(o$mu[signed & o$active[on] == 1] > sign_tol * max(abs(p$f))) ||
        any(o$mu[signed & o$active[on] == 2] < -sign_tol * max(abs(p$f)))
    ) {
      "a multiplier of the wrong sign"
    },
    if (abs(o$value - value) > 1e-12 * scale) {
      "value is not the objective at x"
    }
  )
  if (is.null(out)) character() else out
}

# zuqp#50: the KKT point of the active set that `x` suggests, certified by
# active_set_certificate(), as list(x, active, mu, value), or NULL. Each
# bound and row within `tol` of a finite side (relative to the side and 1)
# is taken as active there, and the KKT system of that set, H x + f + E' mu
# = 0 and E x = e, is solved by SVD in base R (singular values below 1e-14
# of the first dropped). Tried at `tol` 1e-9, 1e-7, 1e-5 and 1e-3 in turn, so
# that a guess a little off still names its set. The guess may come from
# any solver: it is checked, never trusted, and for a convex problem a KKT
# point is optimal.
kkt_certified <- function(problem, x) {
  n <- length(problem$f)
  r <- if (is.null(problem$A)) 0L else nrow(problem$A)
  lo <- c(rep_len(problem$lower, n), rep_len(problem$bl, r))
  up <- c(rep_len(problem$upper, n), rep_len(problem$bu, r))
  M <- rbind(diag(n), problem$A)
  v <- as.vector(M %*% x)
  for (tol in c(1e-9, 1e-7, 1e-5, 1e-3)) {
    at_lo <- is.finite(lo) & abs(v - lo) <= tol * pmax(1, abs(lo))
    at_up <- !at_lo & is.finite(up) & abs(v - up) <= tol * pmax(1, abs(up))
    active <- ifelse(at_lo, 1L, ifelse(at_up, 2L, 0L))
    on <- which(active > 0)
    k <- length(on)
    E <- M[on, , drop = FALSE]
    K <- rbind(cbind(problem$H, t(E)), cbind(E, matrix(0, k, k)))
    rhs <- c(-problem$f, ifelse(active[on] == 1, lo[on], up[on]))
    s <- svd(K)
    keep <- s$d > 1e-14 * s$d[1]
    u <- crossprod(s$u[, keep, drop = FALSE], rhs) / s$d[keep]
    sol <- as.vector(s$v[, keep, drop = FALSE] %*% u)
    xs <- sol[seq_len(n)]
    o <- list(
      x = xs,
      active = active,
      mu = sol[n + seq_len(k)],
      value = sum(problem$f * xs) + 0.5 * sum(xs * (problem$H %*% xs))
    )
    if (!length(active_set_certificate(list(problem = problem, optimum = o)))) {
      return(o)
    }
  }
  NULL
}

# A leaf for enumerate_binaries() (zuqp#52): `solve` (qp_solve() through
# cold_of()) of the leaf with eps_prox 1e-6, then with the defaults, each
# point a guess for kkt_certified(); NULL when the first calls the leaf
# infeasible. A leaf no guess certifies is an error, so the oracle never
# takes a leaf on trust.
certified_leaf <- function(problem, solve = cold_of) {
  for (eps in c(1e-6, -1e-6)) {
    res <- solve(problem, qp_settings(eps_prox = eps))
    if (identical(res$status, "infeasible") && eps > 0) {
      return(NULL)
    }
    o <- if (all(is.finite(res$x))) kkt_certified(problem, res$x)
    if (!is.null(o)) {
      return(o[c("x", "value")])
    }
  }
  stop("certified_leaf: no guess is a certified KKT point")
}

# How `res`, a solve of case$problem, differs from its certified optimum, as
# text, character() when it agrees: an optimal success, x to `tol` relative
# (rel_err()), and the value to `value_tol` of its own size. x is in H's
# null space but for a little, so the value is a difference of terms up to
# 6e8 times larger (j17), and rounding alone moves it by up to about 1e-7
# of itself; the wrong points of main are 1.1e-3 of it off or more.
certified_diff <- function(res, case, tol = 1e-8, value_tol = 1e-6) {
  if (!identical(res$status, "optimal") || !isTRUE(res$success)) {
    return(sprintf("status %s, success %s", res$status, res$success))
  }
  o <- case$optimum
  out <- c(
    if (rel_err(res$x, o$x) > tol) {
      sprintf("x off by %g", rel_err(res$x, o$x))
    },
    if (abs(res$value - o$value) > value_tol * abs(o$value)) {
      sprintf("value %.10g, certified %.10g", res$value, o$value)
    }
  )
  if (is.null(out)) character() else out
}
