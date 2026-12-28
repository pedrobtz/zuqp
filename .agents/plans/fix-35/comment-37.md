**Cause:** the same as #35, at the other end of `daqp_bnb_prox()`'s fixed weights. I verified it with instrumented DAQP alone (`daqp_quadprog()`), so the snap and polish are ruled out.

- `prox_weight()` gives `x3`'s box of width `b3` the weight `1/b3^2`. Its regularisation is `eps/b3^2`, which is 3.2e-20 at `b3 = 1e7`, with `eps = 3.16e-6`.
- In "weigh" mode, `prox_rescale()` then normalises the rows of `M`. The scaling of `x3`'s bound and of row 3 is 1.78e-10 at `1e7`, 1.78e-9 at `1e6` and 1.78e-8 at `1e5`.
- So the incumbent's violations (1.82e3 and 1.83e3 at `1e7`, 0.16 and 0.18 at `1e5`) pass `primal_tol` in the normalised space. The root node is integer-feasible.
- At `1e6`, `x1 = -1.77` sits on its active lower bound. That is the active-residual amplification described at `auxiliary.c:852-856`.

**Outcome in #41.** #35's remedy covers this issue. Every success now reports the re-solved leaf's point, which is feasible. With `H = diag(0, 1, 0)`, `x3` boxed and unit costs:

- `b3 = 1e6`: `optimal_inexact`, `success = FALSE`, with the right point.
- `b3 = 1e7`: `optimal`, right.
- `b3 = 1e5`: `cycling`.

No bound or row violation is reported as a success anywhere in a 180-case grid or in the calibration sweeps. The largest violation among successes is 3.7e-10. The cases are in `test-binary-check.R`.

One related case is left. With costs times 0.01 at `b3 = 1e7`, the incumbent is infeasible and beats its leaf, so the one-sided check passes and reports the feasible leaf of the wrong binary, 4e-7 off. That case is tracked in #40, with the two-sided option measured.
