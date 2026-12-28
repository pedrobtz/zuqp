Fixed in #41 (D18 as amended, design §8), with the approved remedy and DAQP unpatched.

**Cause.** `daqp_bnb_prox()` regularises the problem once, with `prox_weight()`'s fixed weights, and branches on that problem. The unit weight of a direction with no finite bound biases the incumbent when costs are small.

**Remedy.**
- **Re-solve check.** After a branch and bound on the proximal path that ends with flag 1 or 4, zuqp solves the incumbent's leaf again as a continuous problem, with D23's check.
  - When the re-solve passes, its point is reported.
  - The result is `optimal_inexact` with `success = FALSE` when the re-solve fails, or when it beats the incumbent by more than 1e-8 of the objective's terms.
- **Exact regularisation.** A binary with no curvature gets `delta/2 (x - l)(x - u)`, with `delta` the largest diagonal entry of `H`.

**Threshold evidence.**
- Right results stay at or below 1.4e-9: the suite at 8.0e-11, 150 MILPs at 7.0e-10, and the expert's 300-MIQP sweep at 1.4e-9.
- Every flagged incumbent was 4.4e-8 to 8.8e-6 of the terms off the enumerated optimum.
- No status changed in the existing suite (1,391 solves).

**Effect on the indicator family.** It had 10 wrong successes out of 235. After the change all 235 are right.

**Still open:** a wrong binary choice. The re-solve certifies the leaf, not the choice of leaf. 3 of the expert's 300 are still wrong successes, with right leaves. This is tracked in #40.
