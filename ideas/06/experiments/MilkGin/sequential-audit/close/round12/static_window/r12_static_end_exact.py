# -*- coding: utf-8 -*-
"""R12d：静态 ψ 窗口右端精确等于 5/3（h=2/3）的解析证明。

已证（r12_h23_exact.py）：F_s(5/3)=ψ(2/3)=25/81（F 单位）。
R5/R6 已证：对 h∈[h*,2/3] 有 F_s≥ψ（静态 960 策略轨道先验）。
本文件证明：对每个 h∈(2/3,1]（即 κ∈(5/3,2]）都有 F_s(1+h)<ψ(h)。

证明概要（全部符号恒等式 + 初等连续性，无浮点、无 B&B）：
  记 g(x)=x^2(1-2x)/3，对角纯支计划（wd=1/3, wp=0）在 J0 chamber 的悔损为
      f_D(r)=2r0-1+g(r0)+g(r1)+g(r2)。
  1) 1/81-g(x)=(3x-1)^2(6x+1)/81≥0，故 g(x)≤1/81，等号仅在 x=1/3。
  2) D 中两条约束相加给 r0≤h；chamber J0 有 r0≥1/2。令
      φ(x)=2x-1+g(x)+2/81，φ'(x)=2/3+(2/3)(1-x)(3x+2)≥2/3>0 于 [0,1]。
     故 f_D≤φ(r0)≤φ(h)=ψ(h)；等号当且仅当 r=(h,1/3,1/3)。
     J1/J2 由对称性同；MAJ 支 Σg(r_i)≤1/27<ψ(h)。
  3) 对 0<wp≤1/3 考虑 6 支撑对称混合计划 wd=1/3-wp；
     该计划的各 chamber 多项式 = 对角计划 + wp·Δ(r)，其中
      Δ(r)=(r0+r1+r2-2)·(2(r0²+r1²+r2²)-(r0+r1+r2))。
     在唯一等号点 r*=(h,1/3,1/3) 处
      Δ(r*)=(h-4/3)(h-2/3)(2h+1/3)<0  （2/3<h≤1）。
     由连续性：在 r* 的小邻域内 f_D+wpΔ≤ψ-c·wp；在其余紧集上 f_D≤ψ-η (η>0)，
     取 wp 足够小即有 f_D+wpΔ≤ψ-η+wp·C<ψ。故 sup_D f_plan<ψ(h)。
  4) 结论：F_s(κ)<ψ(κ-1) 对全部 κ∈(5/3,2] 严格成立；结合 5/3 处等式与
     [1+h*,5/3] 下界，静态 ψ 窗口的右端精确为 κ=5/3（h=2/3，有理端点，
     无需代数消元）。

入口：python r12_static_end_exact.py
输出：r12_static_end_exact.json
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

r0, r1, r2, x, h = sp.symbols("r0 r1 r2 x h")


def poly_expr(poly):
    e = sp.Integer(0)
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * r0**a * r1**b * r2**c
    return sp.expand(e)


def verify():
    D0 = C12.polys_f(F(1, 3), F(0))
    wp0 = F(1, 1000)
    D1 = C12.polys_f(F(1, 3) - wp0, wp0)
    base = {ch: poly_expr(p) for ch, p in D0.items()}
    pert = {ch: poly_expr(p) for ch, p in D1.items()}

    # Δ = (plan(wp)-plan(0))/wp，对所有 chamber 相同
    Deltas = {}
    for ch in base:
        expr = sp.expand((pert[ch] - base[ch]) / sp.Rational(wp0.numerator, wp0.denominator))
        Deltas[ch] = sp.factor(expr)
    delta_target = sp.factor((r0 + r1 + r2 - 2) *
                             (2 * (r0**2 + r1**2 + r2**2) - (r0 + r1 + r2)))

    g = x**2 * (1 - 2 * x) / 3
    phi = 2 * x - 1 + g + sp.Rational(2, 81)
    psi = 2 * h - 1 + h**2 * (1 - 2 * h) / 3 + sp.Rational(2, 81)

    checks = []
    checks.append(("g 上界恒等式 1/81-g(x)=(3x-1)^2(6x+1)/81",
                   sp.simplify((sp.Rational(1, 81) - g) -
                               (3 * x - 1)**2 * (6 * x + 1) / 81) == 0))
    checks.append(("φ'(x)=2/3+(2/3)(1-x)(3x+2) 且 (1-x)(3x+2)≥0 于 [0,1]",
                   sp.simplify(sp.diff(phi, x) -
                               (sp.Rational(2, 3) + sp.Rational(2, 3) * (1 - x) * (3 * x + 2))) == 0
                   and sp.simplify((1 - x) * (3 * x + 2) - (2 + x - 3 * x**2)) == 0))
    checks.append(("φ(x)=2x-1+g(x)+2/81，φ(h)=ψ(h)",
                   sp.simplify(phi.subs(x, h) - psi) == 0))

    maj = sp.expand(g.subs(x, r0) + g.subs(x, r1) + g.subs(x, r2))
    checks.append(("f_D^MAJ=Σg(r_i)", sp.simplify(base["MAJ"] - maj) == 0))
    for ch, idx in (("J0", 0), ("J1", 1), ("J2", 2)):
        rr = (r0, r1, r2)[idx]
        checks.append((f"f_D^{ch}=2r{idx}-1+Σg(r_i)",
                       sp.simplify(base[ch] - (2 * rr - 1 + maj)) == 0))

    checks.append(("Δ=Δ_MAJ=Δ_J0=Δ_J1=Δ_J2 且等于 (s-2)(2Σr_i²-s)",
                   all(sp.simplify(Deltas[ch] - delta_target) == 0 for ch in Deltas)))

    # 唯一等号点 r*=(h,1/3,1/3)
    rstar = {r0: h, r1: sp.Rational(1, 3), r2: sp.Rational(1, 3)}
    val_star = sp.simplify(base["J0"].subs(rstar))
    dstar = sp.factor(sp.simplify(delta_target.subs(rstar)))
    dstar_target = sp.factor((h - sp.Rational(4, 3)) * (h - sp.Rational(2, 3)) * (2 * h + sp.Rational(1, 3)))
    checks.append(("f_D^J0(h,1/3,1/3)=ψ(h)", sp.simplify(val_star - psi) == 0))
    checks.append(("Δ(h,1/3,1/3)=(h-4/3)(h-2/3)(2h+1/3)",
                   sp.simplify(dstar - dstar_target) == 0))
    checks.append(("h∈(2/3,1] 时 Δ(h,1/3,1/3)<0（三因子符号：-,+,+）",
                   sp.simplify((h - sp.Rational(4, 3)).subs(h, 1)) < 0
                   and sp.simplify((2 * h + sp.Rational(1, 3)).subs(h, sp.Rational(2, 3))) > 0
                   and sp.simplify((h - sp.Rational(2, 3)).subs(h, sp.Rational(2, 3))) == 0))
    slacks = [sp.simplify((h - (r1 + r2 - r0)).subs(rstar)),
              sp.simplify((h - (r0 + r2 - r1)).subs(rstar)),
              sp.simplify((h - (r0 + r1 - r2)).subs(rstar))]
    checks.append(("等号点可行性（h≥2/3>1/3）：约束 slack 为 2h-2/3, 0, 0",
                   sp.simplify(slacks[0] - (2 * h - sp.Rational(2, 3))) == 0
                   and slacks[1] == 0 and slacks[2] == 0))
    checks.append(("MAJ 上界 1/27 < ψ(2/3)=25/81",
                   sp.Rational(1, 27) < sp.Rational(25, 81)))
    checks.append(("ψ 在 [2/3,1] 严格递增：ψ'(h)=2+2h/3-2h²=2/3+(2/3)(1-h)(3h+2)>0",
                   sp.simplify(sp.diff(psi, h) - (2 + sp.Rational(2, 3) * h - 2 * h**2)) == 0
                   and sp.simplify((2 + sp.Rational(2, 3) * h - 2 * h**2) -
                                   (sp.Rational(2, 3) + sp.Rational(2, 3) * (1 - h) * (3 * h + 2))) == 0))

    all_ok = all(ok for _, ok in checks)
    out = dict(
        theorem="静态 ψ 窗口右端精确为 κ=5/3（h=2/3）；对每个 κ∈(5/3,2]，F_s(κ)<ψ(κ-1)",
        endpoint_h="2/3", endpoint_kappa="5/3",
        value_at_endpoint_F="25/81", value_at_endpoint_acc="5/81",
        checks=[{"name": n, "ok": bool(o)} for n, o in checks],
        all_ok=bool(all_ok),
        proof_summary="g≤1/81 唯一零点 1/3；f_D≤φ(r0)≤φ(h)=ψ(h)，等号仅 r*=(h,1/3,1/3)；"
                      "对称混合计划 wp>0 给 f_D+wpΔ，Δ(r*)=(h-4/3)(h-2/3)(2h+1/3)<0；"
                      "固定 h>2/3 取充分小 wp 即 sup_D f_plan<ψ(h)，故 F_s<ψ。",
        note="无浮点、无 B&B；sympy 精确符号核验 + 紧集连续性论证（proof_summary）。",
    )
    return out, checks


def main():
    out, checks = verify()
    path = os.path.join(HERE, "r12_static_end_exact.json")
    with open(path, "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=1)
    for n, ok in checks:
        print(("PASS " if ok else "FAIL ") + n)
    print(f"all_ok={out['all_ok']}; endpoint κ=5/3 (h=2/3)")
    if not out["all_ok"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()