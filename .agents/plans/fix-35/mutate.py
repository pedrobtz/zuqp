import sys
src, name = sys.argv[1], sys.argv[2]
s = open(src).read()
M = {
 "fval-shift": ("? p->user_fval_bound - c", "? p->user_fval_bound"),
 "reg-in-objective": ("      if (regularised(p, j)) continue;\n      for (i = 0; i < n; i++) s += Hj[i] * x[i];", "      for (i = 0; i < n; i++) s += Hj[i] * x[i];"),
 "leaf-keeps-reg": ("      if (p->reg[i] > 0) H[(size_t)i * n + i] = 0;\n    q->H = H;\n    q->f = p->f_user;", "    q->H = H;\n    q->f = p->f;"),
 "side-choice": ("if (fabs(at - lo[i]) <= fabs(at - up[i]))", "if (fabs(at - lo[i]) < fabs(at - up[i]))"),
 "no-coupling-check": ("      none = p->H[(size_t)i * n + j] == 0 && p->H[(size_t)j * n + i] == 0;", "      none = p->H[(size_t)i * n + i] == 0;"),
 "linear-part": ("p->f[j] -= r * (0.5 * p->blower[j] + 0.5 * p->bupper[j]);", "p->f[j] -= r * (0.5 * p->blower[j]);"),
 "gap-terms-one-point": ("const double t = tb > tr ? tb : tr;", "const double t = tr + 0 * tb;"),
}
a, b = M[name]
assert s.count(a) == 1, name
open(src, "w").write(s.replace(a, b))
