# The oracle of test-prepare.R (zuqp#33): zqp_prepare()'s checked path,
# zqp_prepare_checked(), against its fast path, zqp_prepare_fast(), on one
# problem given as a list of qp_solve()'s arguments. Each path's outcome is
# its value, or the first condition it signals: an error, a warning or a
# message.
prepare_outcome <- function(expr) {
  tryCatch(
    list(value = expr, condition = NULL),
    condition = function(cnd) list(value = NULL, condition = cnd)
  )
}

prepare_paths <- function(p) {
  list(
    fast = prepare_outcome(zqp_prepare_fast(
      p$H,
      p$f,
      p$A,
      p$bl,
      p$bu,
      p$lower,
      p$upper
    )),
    checked = prepare_outcome(zqp_prepare_checked(
      p$H,
      p$f,
      p$A,
      p$bl,
      p$bu,
      p$lower,
      p$upper
    ))
  )
}

# What the fast path did with `p`, against the checked path: "fast" when it
# returned the checked path's list, bit for bit; "declined, checked
# refused" or "declined, checked accepted" when it returned NULL; or what
# went wrong: "fast signalled", "fast returned other than a list or NULL",
# "fast accepted, checked refused" or "fast differs".
prepare_verdict <- function(p) {
  out <- prepare_paths(p)
  fast <- out$fast
  checked <- out$checked
  if (!is.null(fast$condition)) {
    return("fast signalled")
  }
  if (is.null(fast$value)) {
    if (is.null(checked$condition)) {
      return("declined, checked accepted")
    }
    return("declined, checked refused")
  }
  if (!is.list(fast$value)) {
    return("fast returned other than a list or NULL")
  }
  if (!is.null(checked$condition)) {
    return("fast accepted, checked refused")
  }
  if (!identical(fast$value, checked$value, num.eq = FALSE)) {
    return("fast differs")
  }
  "fast"
}

# A valid problem with n variables and r rows, x0 feasible, H symmetric to
# the bit.
prepare_base <- function(n, r) {
  M <- matrix(stats::rnorm(n * n), n)
  H <- crossprod(M) + diag(n)
  H[upper.tri(H)] <- t(H)[upper.tri(H)]
  x0 <- stats::rnorm(n)
  A <- matrix(stats::rnorm(r * n), r)
  Ax0 <- as.vector(A %*% x0)
  list(
    H = H,
    f = stats::rnorm(n),
    A = if (r > 0) A,
    bl = if (r > 0) Ax0 - 1,
    bu = if (r > 0) Ax0 + 1,
    lower = x0 - 1,
    upper = x0 + 1
  )
}

# Every kind of value one vector argument can take, valid or not, from `v`
# of its full length: types, names, shapes, lengths, classes, attributes,
# and the values at the edges of what a side may hold.
prepare_vector_variants <- function(v) {
  below <- 1e30 - 2^47
  first <- function(x) replace(v, 1, x)
  variants <- list(
    v,
    as.integer(round(v)),
    replace(as.integer(round(v)), 1, NA),
    stats::setNames(v, paste0("v", seq_along(v))),
    matrix(v, ncol = 1),
    matrix(v, nrow = 1),
    array(v),
    array(v, c(length(v), 1, 1)),
    v[1],
    v[-1],
    c(v, 1),
    NULL,
    numeric(0),
    first(NA),
    first(NaN),
    first(NA_real_),
    first(Inf),
    first(-Inf),
    first(1e30),
    first(-1e30),
    first(below),
    first(-below),
    first(-0),
    first(.Machine$double.xmax),
    as.list(v),
    factor(v),
    as.character(v),
    v > 0,
    structure(v, class = "zuqp_test_class"),
    structure(v, zuqp_test = 1),
    complex(real = v)
  )
  if (length(v) == 1) {
    variants <- c(variants, list(c(v, v)))
  }
  variants
}

# Every kind of value a matrix argument can take, from `M`, which is
# symmetric to the bit when `square` (H).
prepare_matrix_variants <- function(M, square) {
  n <- ncol(M)
  rn <- paste0("r", seq_len(nrow(M)))
  cn <- paste0("c", seq_len(n))
  first <- function(x) replace(M, 1, x)
  variants <- list(
    M,
    `dimnames<-`(M, list(rn, cn)),
    `dimnames<-`(M, list(NULL, cn)),
    `dimnames<-`(M, list(rn, NULL)),
    `storage.mode<-`(round(M), "integer"),
    first(NA),
    first(NaN),
    first(Inf),
    first(-Inf),
    M > 0,
    as.data.frame(M),
    M[, -1, drop = FALSE],
    cbind(M, 1),
    as.vector(M),
    array(M, c(dim(M), 1)),
    structure(M, zuqp_test = 1),
    structure(M, class = "zuqp_test_class"),
    matrix(0, 0, n),
    matrix(complex(real = M), nrow(M))
  )
  if (requireNamespace("Matrix", quietly = TRUE)) {
    variants <- c(
      variants,
      list(Matrix::Matrix(M), Matrix::Matrix(M, sparse = TRUE))
    )
  }
  if (square) {
    off <- if (n > 1) cbind(2, 1) else cbind(1, 1)
    near <- M
    near[off] <- M[off] * (1 + 2^-52) + 2^-1074
    zero_pair <- M
    if (n > 1) {
      zero_pair[1, 2] <- 0
      zero_pair[2, 1] <- -0
    }
    variants <- c(
      variants,
      list(
        near,
        M + 1e-3 * upper.tri(M),
        zero_pair,
        -M,
        diag(0, n),
        1e300 * M,
        matrix(0, 0, 0)
      )
    )
  }
  variants
}

# The problems test-prepare.R compares on: from each base problem, each
# argument in turn replaced by each of its variants, then the sides crossed,
# infinite and equal, then `pairs` problems with two arguments replaced at
# random. A list of argument lists.
prepare_cases <- function(bases, pairs = 0) {
  cases <- list()
  add <- function(p) cases[[length(cases) + 1]] <<- p
  for (b in bases) {
    add(b)
    for (H in c(list(NULL), prepare_matrix_variants(b$H, square = TRUE))) {
      add(utils::modifyList(b, list(H = H), keep.null = TRUE))
    }
    # With no rows, A's variants come from two rows of its own, which
    # NULL sides leave unbounded.
    n <- length(b$f)
    A <- if (is.null(b$A)) matrix(stats::rnorm(2 * n), 2) else b$A
    for (A in c(list(NULL), prepare_matrix_variants(A, square = FALSE))) {
      add(utils::modifyList(b, list(A = A), keep.null = TRUE))
    }
    for (name in c("f", "lower", "upper", "bl", "bu")) {
      v <- if (is.null(b[[name]])) 0 else b[[name]]
      for (x in prepare_vector_variants(v)) {
        p <- b
        p[name] <- list(x)
        add(p)
      }
    }
    # A linear program's f, which gives n.
    for (x in prepare_vector_variants(b$f)) {
      add(utils::modifyList(b, list(H = NULL, f = x), keep.null = TRUE))
    }
    # The sides together: crossed, unbounded, equal, and the wrong
    # infinities.
    add(utils::modifyList(b, list(lower = b$upper + 0.5)))
    add(utils::modifyList(
      b,
      list(lower = -Inf, upper = Inf, bl = -Inf, bu = Inf)
    ))
    add(utils::modifyList(b, list(lower = b$upper)))
    add(utils::modifyList(b, list(lower = Inf)))
    add(utils::modifyList(b, list(upper = -Inf)))
    add(utils::modifyList(b, list(lower = -Inf, upper = -Inf)))
    add(utils::modifyList(b, list(f = NULL), keep.null = TRUE))
    add(utils::modifyList(b, list(H = NULL, f = NULL), keep.null = TRUE))
    if (!is.null(b$A)) {
      add(utils::modifyList(b, list(bl = b$bu + 0.5)))
      add(utils::modifyList(b, list(bl = b$bu)))
      add(utils::modifyList(b, list(bl = Inf)))
      add(utils::modifyList(b, list(bu = -Inf)))
    }
    # Two arguments at once: a plain integer H with a named f, and an
    # integer side with a NaN.
    add(utils::modifyList(
      b,
      list(
        H = `storage.mode<-`(round(b$H), "integer"),
        f = stats::setNames(b$f, paste0("f", seq_len(n)))
      )
    ))
    add(utils::modifyList(
      b,
      list(lower = as.integer(floor(b$lower)), upper = replace(b$upper, 1, NaN))
    ))
  }
  pools <- lapply(bases, function(b) {
    n <- length(b$f)
    r <- if (is.null(b$A)) 0 else nrow(b$A)
    A <- if (is.null(b$A)) matrix(stats::rnorm(2 * n), 2) else b$A
    list(
      H = c(list(NULL), prepare_matrix_variants(b$H, square = TRUE)),
      A = c(list(NULL), prepare_matrix_variants(A, square = FALSE)),
      f = c(list(NULL), prepare_vector_variants(b$f)),
      lower = prepare_vector_variants(b$lower),
      upper = prepare_vector_variants(b$upper),
      bl = prepare_vector_variants(if (r > 0) b$bl else 0),
      bu = prepare_vector_variants(if (r > 0) b$bu else 0)
    )
  })
  for (k in seq_len(pairs)) {
    i <- sample.int(length(bases), 1)
    p <- bases[[i]]
    pool <- pools[[i]]
    for (name in sample(names(pool), 2)) {
      p[name] <- list(pool[[name]][[sample.int(length(pool[[name]]), 1)]])
    }
    add(p)
  }
  cases
}
