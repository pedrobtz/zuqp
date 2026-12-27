# refusal messages say what is wrong

    Code
      qp_solve(diag(2), c(1, NA))
    Condition
      Error in `qp_solve()`:
      ! `f` must be finite: it has NA, NaN or an infinite entry.
    Code
      qp_solve(matrix(c(1, 0.5, 0, 1), 2), c(1, 1))
    Condition
      Error in `qp_solve()`:
      ! `H` must be symmetric: it differs from its transpose by 0.5, past 1e-10 times its largest entry (1).
    Code
      qp_solve(diag(2), c(1, 1), lower = c(0, 3), upper = 2)
    Condition
      Error in `qp_solve()`:
      ! `lower` must not exceed `upper`: at 2, 3 > 2.
    Code
      qp_solve(diag(2), c(1, 1), upper = 1e+30)
    Condition
      Error in `qp_solve()`:
      ! `upper` has 1e+30 at 1: a finite side must be smaller in size than DAQP's infinity, 1e30; use -Inf or Inf.
    Code
      qp_solve(diag(2), c(1, 1), bl = 0)
    Condition
      Error in `qp_solve()`:
      ! `bl` is given, but `A` has no rows for it to bound.
    Code
      qp_solve(NULL, NULL)
    Condition
      Error in `qp_solve()`:
      ! `H` and `f` cannot both be NULL: a linear program (`H = NULL`) needs `f`.
    Code
      qp_solve(diag(2), c(1, 1), A = c(1, 1), bl = 0)
    Condition
      Error in `qp_solve()`:
      ! `A` must be a numeric matrix or a Matrix object.

