import sys
name = sys.argv[1]
M = {
 "two-sided": ("src/zqp_result.c", "return !(rs->gap <= ZQP_BNB_TOL);", "return !(fabs(rs->gap) <= ZQP_BNB_TOL);"),
 "no-report": ("src/zqp_result.c", "  memcpy(out->x, o.x, (size_t)n * sizeof(double));\n  rs->kept = 1;", "  rs->kept = 1;"),
 "no-resolve": ("src/zqp_result.c", "    flagged = resolve(p, out, &rs);", "    flagged = 0;"),
 "resolve-fail-passes": ("src/zqp_result.c", "  if (!pass) return 1;", "  if (!pass) return 0;"),
 "no-reg": ("src/zqp_pack.c", "    zqp_regularise_binaries(p);", "    (void)0;"),
 "model-no-reform": ("src/zqp_model.c", "(p->reg != NULL && (sides || s_H != R_NilValue))", "0"),
 "model-no-rereg": ("src/zqp_model.c", "    zqp_regularise_binaries(p);\n", ""),
 "fval-shift": ("src/zqp_scale.c", "? p->user_fval_bound - c", "? p->user_fval_bound"),
 "leaf-keeps-reg": ("src/zqp_scale.c", "      if (p->reg[i] > 0) H[(size_t)i * n + i] = 0;\n    q->H = H;\n    q->f = p->f_user;", "    q->H = H;\n    q->f = p->f;"),
 "side-choice": ("src/zqp_scale.c", "if (fabs(at - lo[i]) <= fabs(at - up[i]))", "if (fabs(at - lo[i]) > fabs(at - up[i]))"),
}
f, a, b = M[name]
s = open(f).read()
assert s.count(a) == 1, name
open(f, "w").write(s.replace(a, b))
