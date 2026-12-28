Found while fixing #35 and #37 (branch `fix-35-bnb`). The approved remedy, exact regularisation of binaries with no curvature and the one-sided re-solve check of the incumbent's leaf (D18 as amended, design §8), certifies the incumbent's leaf, not the choice of leaf. Two kinds of wrong success remain.

**1. A wrong binary from the regularisation's bias.** The expert's sweep (300 random MIQPs, rank-deficient `H`, costs times 1, 1e-3 and 1e-6, seed 43) still has 3 wrong successes:

| case | cost scale | error (of the value) | error (of the terms) | re-solve gap |
| --- | --- | --- | --- | --- |
| 68 | 1e-6 | 95% | 6.2e-7 | 7.6e-9 |
| 194 | 1e-6 | 16% | 1.5e-8 | 1.5e-9 |
| 238 | 1e-3 | 0.86% | 1.6e-6 | 2.2e-12 |

Each leaf is right, so the re-solve passes. The expert saw 10 such cases before the remedy.

**2. A wrong binary after an infeasible incumbent (the #37 mechanism).** Klee–Minty with `x1` binary, `H = diag(0, 1, 0)`, `b3 = 1e7`, `x3` boxed to `[0, b3]`, costs times 0.01:

- DAQP's incumbent is `(1, 0, 10000015.8)`, with `x3` 15.8 above its bound.
- It is below its leaf's optimum by 2.4e-6 of the terms, so the one-sided check passes.
- The leaf of `x1 = 1` is reported, `optimal` with `success = TRUE`, 4e-7 off (the optimum has `x1 = 0`).

On a grid of 180 such cases (three `H`, `b3` in {125, 1e3, 1e5, 1e6, 1e7}, six cost scales, boxed or not), this is the only wrong success left; before the fix there were 88.

**Options, not decided:**

- A two-sided check, which flags an incumbent below its leaf by more than 1e-8 too. On the grid it flags 10 successes: this wrong one and 9 right ones. None of the suite (outside `test-binary-check.R`), 150 MILPs or the 300-MIQP sweep has a gap below -1e-8: the smallest are -7.6e-11, -5.6e-10 and -1.0e-9. It does not catch kind 1.
- For kind 1, nothing in zuqp short of re-running the tree on the caller's problem.

Scripts: `work/cal-c.R`, `work/km-grid.R` and `work/km-grid-raw.R` in the fix's scratch clone; the measurements are in design §8 ("What it misses").
