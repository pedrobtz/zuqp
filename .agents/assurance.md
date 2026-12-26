# Assurance

How this package meets the shared `assurance.md` rules. CI checks this
file (r-actions `assurance.yml`), so keep the headings and table
columns as they are.

- **Statuses:** a cell is a fact, `gap #<issue>` or `n/a: <reason>`.
- **Kinds:** `compiled` (DAQP's C and zuqp's), `spec` (convex QP
  optimality, the KKT conditions, and `quadprog::solve.QP()`'s interface,
  which `qp_solve_quadprog()` reproduces) and `lifecycle` (a `qp_model()`
  is an external pointer to a DAQP workspace that outlives the call).
  Not `untrusted-input`: zuqp reads R vectors and parses no bytes; design
  open question 7 recommends shipping no problem-file reader, and this
  line changes if one is adopted. Not `emits`.
- **Gaps:** written 2026-12-26, before any code. Each points at the
  roadmap stage issue that fills it. Stage 0 (#5) added the native-check
  and gctorture callers on 2026-12-26. Stage 1 (#6) added `sanitizers`
  with DAQP's C on 2026-12-26, once there was C for UBSan to instrument
  (r-actions#68), and the vendored build's oracles.

## Kinds

`compiled` `spec` `lifecycle`

## Required checks

`Where` names the workflow file under `.github/workflows/` that runs the
check. Add `(own)` when that workflow is the package's own rather than a
call to r-actions.

| Check         | Status  | Where              |
| ------------- | ------- | ------------------ |
| sanitizers    | done    | native-checks.yaml |
| valgrind      | done    | native-checks.yaml |
| rchk          | done    | native-checks.yaml |
| gctorture     | done    | gctorture.yaml     |
| analyzers     | done    | native-checks.yaml |
| alloc-failure | gap #12 |                    |
| mutation      | gap #12 |                    |

## Boundaries

One row per boundary the package crosses. An oracle knows the answer:

- a conformance suite or test vectors;
- a reference implementation;
- a round trip;
- equivalent inputs compared;
- the bytes the other side received.

"No crash" is not an oracle.

<!-- markdownlint-disable MD013 -->
| Boundary | Oracle | Carried by |
| -------- | ------ | ---------- |
| vendored DAQP build | the release archive plus exactly the listed patches (none), byte for byte, and R's own table of the symbols CRAN refuses; DAQP's documented example (analytic solution) and generated problems with a known solution, multipliers and value, solved from C without R on Linux, macOS and Windows; the timer's `TIMELIMIT` | `tools/verify-vendor` (vendor.yaml); `ctest/daqp-test.c` (platforms.yaml); `test-vendor.R`, `test-symbols.R`, `test-info.R` |
| one-shot solutions (`qp_solve()`) | `quadprog::solve.QP()` on random strictly convex problems; the known-solution generator ported from DAQP's Julia tests; scaled KKT residuals of every solution | gap #7 |
| duals and active set | analytic KKT points, one per kind of active constraint | gap #7 |
| exit flags to statuses | DAQP's `constants.h` at the pin, one test per flag DAQP can be made to return, and the `unknown` fallback | gap #7 |
| settings | `daqp_default_settings()` read through C at the pin | gap #7 |
| quadprog interface | `solve.QP()`'s result on the same inputs, and its own example | gap #8 |
| warm-started models | cold solves of the same problems | gap #9 |
| semidefinite problems and LPs | zuactglm's brute-force inner-problem oracle; LPs with published optima | gap #10 |
| binary constraints | brute-force enumeration of the binaries | gap #10 |
| standard QP test set | Maros–Mészáros objectives from `00README.QP`, with scaled KKT residuals | gap #11 |
<!-- markdownlint-enable MD013 -->

## Objects

One row per object that outlives the call that made it. "Sequences" is
the test of its out-of-order use (abort then read, use after end, use
after free). The guard columns name the test, or say why the guard
cannot apply.

| Object                 | Sequences | Fork   | Unwind | Owner  |
| ---------------------- | --------- | ------ | ------ | ------ |
| `qp_model()` workspace | gap #9    | gap #9 | gap #9 | gap #9 |

## Limits

One row per limit the package enforces. "Straddled by" is the test of
`limit - 1`, `limit` and `limit + 1` on every path that reaches it.

<!-- markdownlint-disable MD013 -->
| Limit | Unit | Straddled by |
| ----- | ---- | ------------ |
| finite bound magnitude | `DAQP_INF`, `1e30` | gap #7 |
| symmetry of `H` | relative difference, `1e-10` | gap #7 |
| large-problem warning | variables, 5000 | gap #7 |
| dimensions | `n` and `m`, `INT_MAX` | gap #7 |
| `iter_limit` | iterations per relaxation | gap #7 |
| `meq` | equality columns of `Amat`, `0` to `q` | gap #8 |
| binary constraints | count, `n` | gap #10 |
| `time_limit` | seconds, `0` meaning none | gap #10 |
<!-- markdownlint-enable MD013 -->
