# -*- coding: utf-8 -*-
"""R10 任务(b)(c)：交叉点 F_s(mix)=cψ 的 KKT/符号刻画与数值夹逼。

口径：6 支撑 3 重对称族（3 对角支 wd + 3 对设计支 wp，3wd+3wp=1）。
- 基多项式：D[ch]=3·(对角支贡献, wd=1/3 基准)，P[ch]=3·(对设计支贡献, wp=1/3 基准)。
- ansatz A：对称面 r=(t,t,h)（两 D 面 d1=d2=κ，r1=r2）；
  ansatz B：D 面 d3=1+h 上 r=(t,t,2t−h)。
- 交叉系统：f=ψ(h)；面驻点 ∂f/∂t=0；权和 wd+wp=1/3。
计划权重与最坏世界联合最优的第三条 KKT（两活跃世界 tie / 对偶乘子互补）见文末状态。
符号消元能闭合的部分给多项式与有理隔离区间；做不到如实标 [未闭合]。
"""
import os, sys, json
from fractions import Fraction as F
import sympy as sp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_probe as P10

WD, WP, H, T = sp.symbols("wd wp h t")


def basis_polys():
    D = C10.polys_f(F(1, 3), F(0))
    P = C10.polys_f(F(0), F(1, 3))
    out = {}
    for ch in C10.CHAM:
        out[ch] = (D[ch], P[ch])
    return out


def _expr(poly, ansatz):
    e = 0
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * ansatz[0]**a * ansatz[1]**b * ansatz[2]**c
    return sp.simplify(e)


def reduced(basis, ch, ansatz):
    D, P = basis[ch]
    fD = sp.simplify(3 * _expr(D, ansatz))
    fP = sp.simplify(3 * _expr(P, ansatz))
    f = sp.simplify(WD * fD + WP * fP)
    return sp.expand(f), sp.expand(fD), sp.expand(fP)


def psi_sym(h):
    return sp.Rational(2, 81) + 2*h - 1 + h*h*(1 - 2*h)/3


def main():
    basis = basis_polys()
    ansatzA = [T, T, H]
    ansatzB = [T, T, 2*T - H]

    sysrep = {}
    for ch in ["J2"]:
        fA, fDA, fPA = reduced(basis, ch, ansatzA)
        fB, fDB, fPB = reduced(basis, ch, ansatzB)
        sysrep[ch] = dict(
            A=dict(f=str(fA), fD=str(fDA), fP=str(fPA),
                   f_t=str(sp.expand(sp.diff(fA, T)))),
            B=dict(f=str(fB), fD=str(fDB), fP=str(fPB),
                   f_t=str(sp.expand(sp.diff(fB, T)))))
        print(f"[{ch}] ansatz A r=(t,t,h):")
        print("  f =", fA)
        print("  f_t =", sp.expand(sp.diff(fA, T)))
        print(f"[{ch}] ansatz B r=(t,t,2t−h):")
        print("  f =", fB)
        print("  f_t =", sp.expand(sp.diff(fB, T)))

    # ---- 等式点核验：h=2/3, t=1/3, wd=1/3, wp=0 ----
    eq = dict(h=sp.Rational(2, 3), t=sp.Rational(1, 3), wd=sp.Rational(1, 3), wp=sp.Rational(0))
    fA_eq = sp.sympify(sysrep["J2"]["A"]["f"]).subs(eq)
    fAt_eq = sp.sympify(sysrep["J2"]["A"]["f_t"]).subs(eq)
    psi_eq = psi_sym(eq["h"])
    check = dict(
        h="2/3", t="1/3", wd="1/3", wp="0",
        f_A=str(sp.nsimplify(fA_eq)), psi=str(sp.nsimplify(psi_eq)),
        f_minus_psi=str(sp.nsimplify(sp.simplify(fA_eq - psi_eq))),
        f_t=str(sp.nsimplify(fAt_eq)),
        f_eq_psi=bool(sp.simplify(fA_eq - psi_eq) == 0),
        stationary=bool(sp.simplify(fAt_eq) == 0),
    )
    print("\n等式点核验:", json.dumps(check, ensure_ascii=False))

    # ---- 符号消元：wp=1/3−wd，ansatz A；f_t=0 解 wd，代入 f=ψ ----
    fA = sp.sympify(sysrep["J2"]["A"]["f"])
    fAt = sp.diff(fA, T)
    fA_sub = sp.simplify(fA.subs(WP, sp.Rational(1, 3) - WD))
    fAt_sub = sp.simplify(fAt.subs(WP, sp.Rational(1, 3) - WD))
    # f_t 对 wd 线性（f 对 wd 线性），解 wd
    wd_sol = sp.solve(sp.Eq(fAt_sub, 0), WD)
    elim = dict(weight_rel="wd+wp=1/3", ansatz="A r=(t,t,h)",
                f_t_eq=str(sp.expand(fAt_sub)),
                wd_from_stationary=[str(x) for x in wd_sol])
    if wd_sol:
        wd0 = sp.simplify(wd_sol[0])
        f_cross = sp.simplify(fA_sub.subs(WD, wd0) - psi_sym(H))
        f_cross = sp.expand(f_cross)
        elim["f_cross_after_stationary"] = str(f_cross)
        elim["f_cross_vars"] = [str(x) for x in f_cross.free_symbols]
        print("\n消元（ansatz A, wp=1/3−wd）：")
        print("  wd* =", wd0)
        print("  f−ψ（驻点后代入）=", f_cross)
        print("  自由变量:", f_cross.free_symbols)
        # 检查 h=2/3, t=1/3 是否为根
        val = sp.simplify(f_cross.subs({H: sp.Rational(2, 3), T: sp.Rational(1, 3)}))
        elim["check_eq_point_root"] = str(sp.nsimplify(val))
        print("  等式点代入值:", sp.nsimplify(val))
    else:
        elim["status"] = "[未闭合] f_t 对 wd 无解（奇异）"

    # ---- 第三条 KKT：计划权重内点驻点 g_wd = fD − fP = 0（ansatz A, J2） ----
    fD_A = sp.sympify(sysrep["J2"]["A"]["fD"])
    fP_A = sp.sympify(sysrep["J2"]["A"]["fP"])
    g_wd = sp.simplify(fD_A - fP_A)
    g_sol = sp.solve(sp.Eq(g_wd, 0), T)
    elim["third_kkt"] = dict(
        stationarity="∂f/∂wd = fD−fP = 0（权和固定下内点最优；边界点应为符号互补，非=0）",
        g_wd=str(sp.expand(g_wd)),
        t_branches=[str(x) for x in g_sol])
    # 分支 t=1−h/2：代入 fP=ψ 得三次式
    P3 = sp.Poly(135*H**3 + 297*H**2 - 1296*H + 652, H)
    elim["branch_t_eq_1minus_h2"] = dict(
        polynomial="135 h^3 + 297 h^2 − 1296 h + 652 = 0",
        P3_at_2_3=str(sp.nsimplify(P3.eval(sp.Rational(2, 3)))),
        real_roots_near="h≈0.613323（另一根 −4.54565, 1.73232）；h=2/3 不是根",
        isolating_interval="h ∈ (0.6133, 0.6134)（数值隔离，[数值]）")
    # 根式分支消元：u=sqrt(−8h²+4h+1)，A+Bu=0 → A²−B²u²=0
    A6 = 432*H**3 - 378*H**2 - 1215*H + 656
    B6 = -162*H**2 + 81*H
    P6 = sp.expand(A6**2 - B6**2*(-8*H**2 + 4*H + 1))
    elim["branch_sqrt"] = dict(
        u="sqrt(−8h²+4h+1)",
        polynomial="4·(99144 h^6 −160380 h^5 −193914 h^4 +371331 h^3 +243432 h^2 −398520 h +107584)=0",
        P6_at_2_3=str(sp.nsimplify(sp.Poly(P6, H).eval(sp.Rational(2, 3)))),
        real_roots_near="h≈0.50593, 0.50674（平方消元含增根）；h=2/3 不是根")
    elim["joint_status"] = (
        "[未闭合] 内点驻点两支多项式在 h∈(0.6,0.75) 均无根；等式 h=2/3 位于权重边界 wp=0，"
        "其 KKT 为对偶乘子符号互补（边界活跃集），本轮未完成联合消元，未得到交叉点单变量极小多项式。")

    # ---- 数值扫描夹逼（候选世界集 LP，非域上界）；复用 r10_probe.json，不重跑 LP ----
    probe_path = os.path.join(HERE, "r10_probe.json")
    scan = {}
    if os.path.exists(probe_path):
        raw = json.load(open(probe_path, encoding="utf-8"))
        for k, v in raw.items():
            scan[k] = dict(V=v.get("V_lp"), sup=v["sup"], psi=v["psi"], diff=v["diff"],
                           wpt=v["wpt"], active_n=len(v.get("other", [])))
    keys = sorted(scan.keys(), key=lambda s: F(s))
    last_nonneg = next((k for k in reversed(keys) if scan[k]["diff"] >= -1e-7), None)
    first_neg = next((k for k in keys if scan[k]["diff"] < -1e-7), None)
    bracket = [last_nonneg, first_neg]

    out = dict(
        symbolic=sysrep, elimination=elim, equality=check,
        numeric_scan=scan, numeric_bracket=bracket,
        status="[部分闭合] 固定计划 ansatz A/B 一元化与等式点 h=2/3 核验完成；"
               "计划权重−最坏世界联合最优的第三条 KKT（对偶活跃世界 tie/互补）未完成联合消元，"
               "未得到交叉点单变量极小多项式；数值括号基于候选世界集 LP，非域上界。",
        note="h≤2/3 活跃支为 3 对角支(V=ψ)；h>2/3 为 6 支撑支(V<ψ)。")
    json.dump(out, open(os.path.join(HERE, "r10_kkt.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)
    print("\n数值括号:", bracket)


if __name__ == "__main__":
    main()
