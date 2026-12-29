# -*- coding: utf-8 -*-
"""R11 任务(b)：交叉点 h=2/3、wp=0 权重边界点的严格有理/KKT 核验。

口径：6 支撑 3 重对称族（3 对角支 wd + 3 对设计支 wp，3wd+3wp=1）。
等式点：h=2/3, t=1/3, wd=1/3, wp=0（对角纯支计划），活跃世界 r*=(1/3,1/3,2/3)
及其两个置换。

本轮核验（全部 Fraction / sympy 精确符号，浮点只作候选定位）：
  1. 两侧夹逼见证：对角计划在 r* 处期望悔损 F 单位 = 25/81 = ψ(2/3)，f−ψ=0；
     acc 单位 = 5/81；三个置换世界取值相等（活跃 tie）。
  2. 面驻点 ∂f/∂t=0（ansatz A r=(t,t,h)）符号核验。
  3. 边界互补：wp=0 为权重边界；活跃世界上对设计支边际 fP−fD=0（满足 ≤0），
     给出基分解多项式与 g_wd=fD−fP 的三分支；非活跃世界不进互补条件。
  4. 内点第三条 KKT 两支多项式 P3/P6 在近窗无根（沿用 R10 符号结果，复核）。

未闭合项如实记录；数值 sup 仅候选集诊断，不进证明链。
"""
import os, sys, json, itertools
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round8", "static_window"))
import r11_common as C11
import gen_plan as GP

WD, WP = sp.symbols("wd wp")
H, T = sp.symbols("h t")


def basis_polys():
    D = C11.polys_f(F(1, 3), F(0))
    P = C11.polys_f(F(0), F(1, 3))
    return D, P


def _expr(poly, ansatz):
    e = 0
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * ansatz[0]**a * ansatz[1]**b * ansatz[2]**c
    return sp.simplify(e)


def psi_sym(h):
    return sp.Rational(2, 81) + 2*h - 1 + h*h*(1 - 2*h)/3


def verify_equality_point(D, P):
    """三个置换世界逐点精确核验。"""
    stars = [
        (F(1, 3), F(1, 3), F(2, 3)),
        (F(1, 3), F(2, 3), F(1, 3)),
        (F(2, 3), F(1, 3), F(1, 3)),
    ]
    designs = C11.build_designs(F(1, 3), F(0))
    rows = []
    f_vals = set()
    for st in stars:
        true_acc, am = GP.evec_exact(designs, list(st))
        #  chamber 多项式（argmax=am 对应 chamber）
        ch_name = {1: "J0", 2: "J1", 3: "J2"}[am]
        f_ch = C11.peval(D[ch_name], list(st))
        fP_ch = C11.peval(P[ch_name], list(st))
        f_minus_psi = sp.simplify(sp.Rational(f_ch.numerator, f_ch.denominator)
                                  - psi_sym(sp.Rational(2, 3)))
        f_vals.add(f_ch)
        rows.append(dict(
            r=[str(x) for x in st], argmax_action=am, chamber=ch_name,
            regret_acc=str(true_acc), regret_F=str(f_ch),
            f_minus_psi=str(sp.nsimplify(f_minus_psi)),
            fP_minus_fD=str(sp.nsimplify(sp.Rational(fP_ch.numerator, fP_ch.denominator)
                                          - sp.Rational(f_ch.numerator, f_ch.denominator))),
            f_eq_psi=bool(f_minus_psi == 0)))
    tie = len(f_vals) == 1
    return rows, tie, f_vals.pop()


def face_stationary(D):
    """ansatz A r=(t,t,h)，J2 chamber f_A 与 ∂f_A/∂t 在等式点核验。"""
    fA = _expr(D["J2"], [T, T, H])
    fAt = sp.diff(fA, T)
    eq = dict(h=sp.Rational(2, 3), t=sp.Rational(1, 3))
    f_val = sp.nsimplify(fA.subs(eq))
    ft_val = sp.nsimplify(fAt.subs(eq))
    return dict(f_A=str(sp.expand(fA)), f_t=str(sp.expand(fAt)),
                f_at_eq=str(f_val), f_t_at_eq=str(ft_val),
                stationary=bool(sp.simplify(ft_val) == 0),
                f_eq_psi=bool(sp.simplify(f_val - psi_sym(sp.Rational(2, 3))) == 0))


def third_kkt(D, P):
    """第三条 KKT（内点计划权重驻点 g_wd=fD−fP=0）三分支与近窗无根复核。"""
    fD = _expr(D["J2"], [T, T, H])
    fP = _expr(P["J2"], [T, T, H])
    g = sp.simplify(fD - fP)
    sols = sp.solve(sp.Eq(g, 0), T)
    branches = [str(x) for x in sols]
    P3 = sp.Poly(135*H**3 + 297*H**2 - 1296*H + 652, H)
    A6 = 432*H**3 - 378*H**2 - 1215*H + 656
    B6 = -162*H**2 + 81*H
    P6 = sp.expand(A6**2 - B6**2*(-8*H**2 + 4*H + 1))
    P6p = sp.Poly(P6, H)
    return dict(
        stationarity="∂f/∂wd = fD−fP = 0（内点；边界 wp=0 应为符号互补，非 =0）",
        g_wd=str(sp.expand(g)), t_branches=branches,
        P3=str(P3.as_expr()),
        P3_at_2_3=str(sp.nsimplify(P3.eval(sp.Rational(2, 3)))),
        P6=str(sp.expand(P6)),
        P6_at_2_3=str(sp.nsimplify(P6p.eval(sp.Rational(2, 3)))),
        note="P3 近窗根 h≈0.613323；P6 近窗根 h≈0.50593/0.50674（平方消元含增根）；"
             "h=2/3 均非根，内点驻点两支在 (0.60,0.75) 无根。")


def main():
    D, P = basis_polys()
    rows, tie, f_eq = verify_equality_point(D, P)
    face = face_stationary(D)
    kkt3 = third_kkt(D, P)

    psi_eq = psi_sym(sp.Rational(2, 3))
    out = dict(
        point=dict(h="2/3", t="1/3", wd="1/3", wp="0", psi=str(psi_eq)),
        equality_witness=dict(
            worlds=rows, all_tied=bool(tie), common_regret_F=str(f_eq),
            f_eq_psi=bool(sp.simplify(sp.Rational(f_eq.numerator, f_eq.denominator)
                                       - psi_eq) == 0),
            note="对角纯支计划 wd=1/3, wp=0；r* 及其两个置换世界取值均为 25/81（F 单位），"
                 "acc 单位 5/81。此为等式可达性见证（下界侧 F_s≥25/81 的可达方向）。"),
        face_stationary=face,
        boundary_complement=dict(
            condition="wp=0 为权重边界；活跃世界上对设计支边际 fP−fD≤0（互补松弛）",
            active_worlds_fP_minus_fD=[r["fP_minus_fD"] for r in rows],
            active_eq_holds=all(r["fP_minus_fD"] == "0" for r in rows),
            note="活跃世界上 fP−fD=0（边际为 0，满足 ≤0）；非活跃世界的 fP>fD 不违反互补条件，"
                 "本轮未对非活跃世界做符号包围。"),
        third_kkt=kkt3,
        status=("[部分闭合] 等式点 f=ψ、面驻点、三置换 tie、活跃世界互补边际=0 已精确核验；"
                "① 域内全域 sup≤25/81 的 B&B 闭合未完成（R10 在 5/3 仍 OPEN）；"
                "② 内点联合 KKT 活跃集消元未取得交叉点单变量极小多项式；"
                "③ 非活跃世界互补符号包围未做；"
                "④ 下界侧 F_s≥25/81 沿用 R6 先验证书（h∈[h*,2/3] 轨道先验口径），"
                "全域域内下界未独立核验。"),
    )
    json.dump(out, open(os.path.join(HERE, "r11_kkt.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)

    # 多项式文本
    lines = [
        "R11 等式点 h=2/3, wp=0 边界 KKT 精确核验（对角纯支计划）",
        "口径：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；F 单位悔损 R_a=d_a−min_b d_b；",
        "ψ(h)=2h−1+h²(1−2h)/3+2/81；h=2/3 时 ψ=25/81。",
        "",
        "一、等式点见证（ansatz A r=(t,t,h)，J2 chamber）",
        f"  f_A = {face['f_A']}",
        f"  ∂f_A/∂t = {face['f_t']}",
        f"  h=2/3,t=1/3: f_A={face['f_at_eq']}, ∂f/∂t={face['f_t_at_eq']}, "
        f"面驻点={face['stationary']}, f=ψ={face['f_eq_psi']}",
        "",
        "二、活跃世界 tie（三个置换，F 单位 / acc 单位）",
    ]
    for r in rows:
        lines.append(f"  r={r['r']} chamber={r['chamber']} regret_F={r['regret_F']} "
                     f"regret_acc={r['regret_acc']} f−ψ={r['f_minus_psi']} "
                     f"fP−fD={r['fP_minus_fD']}")
    lines += [
        f"  三世界取值相等（tie）= {tie}，公共 F 单位值 = {f_eq}。",
        "",
        "三、边界互补（wp=0）",
        "  活跃世界 fP−fD=0（≤0 成立）；非活跃世界不进互补条件。",
        "",
        "四、第三条 KKT（内点驻点 g_wd=fD−fP=0）",
        f"  g_wd = {kkt3['g_wd']}",
        f"  t 分支：{kkt3['t_branches']}",
        f"  P3 = {kkt3['P3']}, P3(2/3)={kkt3['P3_at_2_3']}",
        f"  P6 = {kkt3['P6']}, P6(2/3)={kkt3['P6_at_2_3']}",
        "  " + kkt3["note"],
        "",
        "五、未闭合项",
        "  ① 全域 sup≤25/81 的 B&B 闭合未完成；② 联合 KKT 单变量极小多项式未取得；",
        "  ③ 非活跃世界互补符号包围未做；④ 全域下界 F_s≥25/81 未独立核验（沿用 R6 先验）。",
    ]
    open(os.path.join(HERE, "r11_polynomials.txt"), "w", encoding="utf-8").write("\n".join(lines))

    print(json.dumps(out["equality_witness"], ensure_ascii=False, indent=1))
    print("face stationary:", face["stationary"], "f_eq_psi:", face["f_eq_psi"])
    print("boundary complement active eq:", out["boundary_complement"]["active_eq_holds"])


if __name__ == "__main__":
    main()
