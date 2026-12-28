import sys
name = sys.argv[1]
M = {
 "km-leaf-x3": ("x <- c(x1, 0, problem$bu[3] - 8 * x1)", "x <- c(x1, 0, problem$bu[3] - 4 * x1)"),
 "indicator-leaf-value": ("value = 0.5 * sum(x * (problem$H %*% x))", "value = 0.5 * sum(x * (q$H %*% x))"),
 "wrong-success-no-feas": ("  if (!isTRUE(k$infeasibility <= primal_tol)) {", "  if (FALSE) {"),
 "indicator-miqp-no-zero": ("  p$H[seq_len(nb), ] <- 0\n", ""),
}
a, b = M[name]
f = "tests/testthat/helper-binary.R"
s = open(f).read(); assert s.count(a) == 1, name
open(f, "w").write(s.replace(a, b))
