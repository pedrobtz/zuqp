# Update a model in place

Changes part of the problem a
[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md)
holds, keeping DAQP's workspace and the working set of the last solve,
so that the next
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md)
starts warm. Each argument given replaces that part of the problem;
`NULL`, the default, leaves it as it is (so a side is made unbounded
with `-Inf` or `Inf`, not `NULL`). DAQP updates only what changed: an
update of `f` or of the sides is cheap, and one of `H` or `A` factorises
the working set again.

## Usage

``` r
qp_update(
  m,
  f = NULL,
  bl = NULL,
  bu = NULL,
  lower = NULL,
  upper = NULL,
  H = NULL,
  A = NULL
)
```

## Arguments

- m:

  A model, from
  [`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md).

- f:

  The linear term, a vector of length `n`.

- bl, bu:

  The sides of the rows of `A`, vectors of length `nrow(A)` or 1.

- lower, upper:

  Bounds on `x`, vectors of length `n` or 1.

- H:

  The quadratic term, an `n` by `n` symmetric matrix, for a model made
  with one.

- A:

  The constraint matrix, of the model's dimensions.

## Value

`m`, invisibly.

## Details

The model is changed in place, and every copy of it sees the change.

## Refusals

The arguments are checked as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
checks them, and against the model: `H` and `A` must keep their
dimensions, the vectors their lengths, every bound and row its equality
status (equal sides or not), every binary bound and row both its sides
finite, and a model made with `H = NULL` takes no `H`. A refusal is an
error of class `zuqp_invalid_argument`, raised before anything reaches
the model, which is left exactly as it was, whichever argument was at
fault.

## Updates DAQP refuses

DAQP checks an update as it forms it. An update it finds infeasible (a
zero row of `A` whose sides exclude 0, inconsistent equalities) is not
an error, as infeasibility is a status: the model holds the updated
problem, and
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md)
reports `"infeasible"` for it. An update DAQP refuses for another reason
(a singular `H` with `eps_prox = 0`) raises an error of class
`zuqp_setup_error` naming DAQP's status, as
[`qp_solve()`](https://pedrobtz.github.io/zuqp/reference/qp_solve.md)
does for the same problem; the model still holds the updated problem,
and each solve reports that status. Either way DAQP forms the refused
part again at each solve, and the next update it accepts clears it
(D19). A model set up again this way, whose memory DAQP could not
allocate, raises `zuqp_alloc_error` from the update or solve that set it
up; it holds the problem, and the next update or solve tries again.

## See also

[`qp_model()`](https://pedrobtz.github.io/zuqp/reference/qp_model.md),
[`qp_solve_model()`](https://pedrobtz.github.io/zuqp/reference/qp_solve_model.md).

## Examples

``` r
m <- qp_model(diag(2), c(-1, -1), lower = 0, upper = 2)
qp_solve_model(m)$x
#> [1] 1 1
qp_update(m, f = c(-3, 1), upper = c(1, 2))
qp_solve_model(m)$x
#> [1] 1 0
```
