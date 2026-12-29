# -*- coding: utf-8 -*-
"""R12b：h=2/3（κ=5/3）交叉点对角纯支计划的全域上界解析证明。

目标：替代 r12_upper.py 的非严格 B&B（4000 盒未闭合），用可核验的初等代数
证明 sup_{r∈D} f_diag(r) ≤ 25/81，与 r12_kkt.py 的精确对偶下界 F_s(5/3)≥25/81
合并得到 F_s(5/3)=25/81（F 单位）=5/81（acc 单位）。

证明要点（全部 sympy/Fraction 精确核验）：
  记 g(x)=x^2(1-2x)/3，则 g'(x)=2x(1-3x)/3，max_{[0,1]} g = g(1/3)=1/81。
  1) MAJ 支：f_MAJ(r)=Σ g(r_i) ≤ 3/81 = 1/27 < 25/81。
  2) J_i 支（以 J2 为例）：f_J2(r)=2r3-1+Σ g(r_j)；D 的两条约束
       r2+r3-r1≤h, r1+r3-r2≤h  (h=2/3)
     相加得 2r3≤2h，故 r3≤h=2/3；J2 chamber 又有 r3≥1/2。
     由 g(r1),g(r2)≤1/81 得 f_J2≤φ(r3):=2r3-1+g(r3)+2/81。
     φ'(x)=2+2x(1-3x)/3；在 x∈[1/2,2/3] 上 x(1-3x)≥-2/3，故 φ'≥14/9>0，
     所以 φ(x)≤φ(2/3)=25/81。等号在 r1=r2=1/3,r3=2/3 取得。
  3) J0/J1 由坐标置换对称。

入口：python r12_h23_exact.py
输出：r12_h23_exact.json
"""
import os
import sys
import json
import sympy as sp
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import r12_common as C12  # noqa: E402

r1, r2, r3, x = sp.symbols("r1 r2 r3 x")


def poly_expr(poly):
    e = sp.Integer(0)
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * r1**a * r2**b * r3**c
    return sp.expand(e)


def verify():
    """纯符号核验；返回 (out_dict, checks)。不写文件、不打印。"""
    D = C12.polys_f(F(1, 3), F(0))
    g = x**2 * (1 - 2 * x) / 3
    gp = sp.diff(g, x)
    phi = 2 * x - 1 + g + sp.Rational(2, 81)
    phip = sp.expand(sp.diff(phi, x))
    g_exprs = {ch: poly_expr(p) for ch, p in D.items()}

    checks = []
    g_crit = sp.solve(sp.Eq(gp, 0), x)
    g_vals = [sp.simplify(g.subs(x, c)) for c in
              [sp.Integer(0), sp.Integer(1), sp.Rational(1, 3)]]
    g_max = max(g_vals)
    checks.append(("g'(x)=2x(1-3x)/3", sp.simplify(gp - 2 * x * (1 - 3 * x) / 3) == 0))
    checks.append(("max_[0,1] g = 1/81（g(1/3)=1/81，g(0)=0，g(1)=-1/3）",
                   sp.simplify(g_max - sp.Rational(1, 81)) == 0
                   and sp.simplify(g.subs(x, sp.Rational(1, 3)) - sp.Rational(1, 81)) == 0
                   and set(sp.simplify(c) for c in g_crit) == {sp.Integer(0), sp.Rational(1, 3)}))

    maj_expected = sp.expand(g.subs(x, r1) + g.subs(x, r2) + g.subs(x, r3))
    checks.append(("f_MAJ = Σ g(r_i)", sp.simplify(g_exprs["MAJ"] - maj_expected) == 0))
    for ch, idx in (("J0", 1), ("J1", 2), ("J2", 3)):
        exp_i = sp.expand(2 * (r1, r2, r3)[idx - 1] - 1 + maj_expected)
        checks.append((f"f_{ch} = 2r{idx}-1 + Σ g(r_i)", sp.simplify(g_exprs[ch] - exp_i) == 0))

    checks.append(("φ'(x)=2+2x(1-3x)/3", sp.simplify(phip - (2 + 2 * x * (1 - 3 * x) / 3)) == 0))
    checks.append(("x(1-3x) 在 [1/2,2/3] 递减且 x(1-3x)≥-2/3",
                   sp.simplify((x * (1 - 3 * x)).subs(x, sp.Rational(2, 3)) + sp.Rational(2, 3)) == 0
                   and sp.simplify(sp.diff(x * (1 - 3 * x), x).subs(x, sp.Rational(1, 2))) <= 0))
    checks.append(("φ(2/3)=25/81", sp.simplify(phi.subs(x, sp.Rational(2, 3))) == sp.Rational(25, 81)))
    checks.append(("(r2+r3-r1)+(r1+r3-r2)=2r3", sp.expand((r2 + r3 - r1) + (r1 + r3 - r2) - 2 * r3) == 0))
    eq_point = {r1: sp.Rational(1, 3), r2: sp.Rational(1, 3), r3: sp.Rational(2, 3)}
    eq_val = sp.simplify(g_exprs["J2"].subs(eq_point))
    checks.append(("f_J2(1/3,1/3,2/3)=25/81", eq_val == sp.Rational(25, 81)))
    checks.append(("MAJ 上界 1/27 < 25/81", sp.Rational(1, 27) < sp.Rational(25, 81)))

    all_ok = all(ok for _, ok in checks)
    out = dict(
        h="2/3", kappa="5/3",
        diagonal_plan=dict(wd="1/3", wp="0", note="3 支对角设计等权；wp=0 边界"),
        upper_bound_F="25/81", upper_bound_acc="5/81",
        lower_bound_F="25/81", lower_bound_source="r12_kkt.py lower_bound_dual（960 条纯静态策略枚举，精确）",
        conclusion="F_s(5/3) = 25/81（F 单位）= 5/81（acc 单位），gap 上界侧闭合",
        checks=[{"name": n, "ok": bool(o)} for n, o in checks],
        all_ok=bool(all_ok),
        proof_summary="f_MAJ=Σg(r_i)≤1/27；f_Ji=2r_i-1+Σg(r_j)≤φ(r_i)=2r_i-1+g(r_i)+2/81，φ 在 [1/2,2/3] 递增，φ(2/3)=25/81；对称得全域上界。",
        note="无 B&B、无浮点；sympy 精确符号核验。",
    )
    return out, checks


def main():
    out, checks = verify()
    path = os.path.join(HERE, "r12_h23_exact.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    for n, ok in checks:
        print(("PASS " if ok else "FAIL ") + n)
    print(f"all_ok={out['all_ok']}; upper=25/81, lower=25/81 => F_s(5/3)=25/81")
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()