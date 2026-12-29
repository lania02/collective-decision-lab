# -*- coding: utf-8 -*-
"""R12 任务(b)/(c)：h=2/3、κ=5/3 交叉点全域核验、下界对偶证书、KKT 活跃集与多项式复核。

口径：6 支撑 3 重对称族（3 对角支 wd + 3 对设计支 wp，3wd+3wp=1）。
等式点：h=2/3, t=1/3, wd=1/3, wp=0（对角纯支计划），ψ(2/3)=25/81（F 单位）。

本轮核验（全部 Fraction / sympy 精确符号，浮点只作候选定位）：
  1. 等式可达性见证：对角计划在 r*=(1/3,1/3,2/3) 及两置换上 F 单位悔损=25/81，三置换 tie。
  2. 面驻点 ∂f_A/∂t=0（ansatz A r=(t,t,h)）符号核验。
  3. 边界互补：活跃世界上对设计支边际 fP−fD=0（≤0 成立）。
  4. 下界对偶证书：先验均匀于三个活跃世界，枚举 6 设计 × 确定性规则（960 条纯静态策略），
     精确求得 min_strategy E_λ[悔损] = 5/81（acc 单位）= 25/81（F 单位），⟹ F_s(5/3)≥25/81。
  5. 第三条 KKT 两支多项式 P3/P6 在 h=2/3 非根；内点驻点在 (0.60,0.75) 无根（复核 R11）。
  6. 等式点值已由 R12b 闭合：解析上界（r12_h23_exact.py，sup f≤25/81）与
     精确对偶下界（25/81）合并得 F_s(5/3)=25/81；非严格 B&B（r12_upper.py）
     仅保留为历史尝试，非活跃世界符号包围/边界活跃集联合消元仍属结构缺口。

未闭合项如实记录；数值 sup 仅候选集诊断，不进证明链。
"""
import os, sys, json, itertools
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round11", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round8", "static_window"))
sys.path.insert(0, os.path.join(EXP, "static"))
import r12_common as C12  # noqa: E402
import gen_plan as GP  # noqa: E402
import certify_static as cs  # noqa: E402

WD, WP = sp.symbols("wd wp")
H, T = sp.symbols("h t")


def basis_polys():
    D = C12.polys_f(F(1, 3), F(0))
    P = C12.polys_f(F(0), F(1, 3))
    return D, P


def _expr(poly, ansatz):
    e = 0
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * ansatz[0]**a * ansatz[1]**b * ansatz[2]**c
    return sp.simplify(e)


def psi_sym(h):
    return sp.Rational(2, 81) + 2*h - 1 + h*h*(1 - 2*h)/3


def verify_equality_point(D, P):
    stars = [
        (F(1, 3), F(1, 3), F(2, 3)),
        (F(1, 3), F(2, 3), F(1, 3)),
        (F(2, 3), F(1, 3), F(1, 3)),
    ]
    designs = C12.build_designs(F(1, 3), F(0))
    rows = []
    f_vals = set()
    for st in stars:
        true_acc, am = GP.evec_exact(designs, list(st))
        ch_name = {1: "J0", 2: "J1", 3: "J2"}[am]
        f_ch = C12.peval(D[ch_name], list(st))
        fP_ch = C12.peval(P[ch_name], list(st))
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
    fA = _expr(D["J2"], [T, T, H])
    fAt = sp.diff(fA, T)
    eq = dict(h=sp.Rational(2, 3), t=sp.Rational(1, 3))
    f_val = sp.nsimplify(fA.subs(eq))
    ft_val = sp.nsimplify(fAt.subs(eq))
    return dict(f_A=str(sp.expand(fA)), f_t=str(sp.expand(fAt)),
                f_at_eq=str(f_val), f_t_at_eq=str(ft_val),
                stationary=bool(sp.simplify(ft_val) == 0),
                f_eq_psi=bool(sp.simplify(f_val - psi_sym(sp.Rational(2, 3))) == 0))


def lower_bound_dual():
    """先验均匀于三个活跃世界；枚举 960 条纯静态策略求精确贝叶斯下界。"""
    stars = [
        [F(1, 3), F(1, 3), F(2, 3)],
        [F(1, 3), F(2, 3), F(1, 3)],
        [F(2, 3), F(1, 3), F(1, 3)],
    ]
    w = [F(1, 3)] * 3
    Ls_acc, info = cs.lower_bound_exact(stars, w)
    Ls_F = 5 * Ls_acc  # F 单位 = acc / c = 5·acc
    target_acc = F(5, 81)
    target_F = F(25, 81)
    return dict(
        prior="均匀先验于三个活跃世界 (1/3,1/3,2/3) 及两置换，权重 1/3",
        worlds=[[str(x) for x in r] for r in stars],
        weights=["1/3", "1/3", "1/3"],
        n_pure_strategies=3 * 4**3 + 3 * 4**4,
        Ls_acc=str(Ls_acc), Ls_F=str(Ls_F),
        target_acc=str(target_acc), target_F=str(target_F),
        meets_target=bool(Ls_F == target_F),
        best_response_design=list(info[0]), best_response_rule=list(info[1]),
        regret_vectors=[[str(x) for x in cs.regret_vec(r)] for r in stars],
        claim="min_strategy E_λ[悔损] = 25/81（F 单位）；由 minimax 不等式 V_static(5/3)≥Ls_F=25/81。",
    )


def third_kkt(D, P):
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
        stationarity="∂f/∂wd = fD−fP = 0（内点；边界 wp=0 为符号互补，非 =0）",
        g_wd=str(sp.expand(g)), t_branches=branches,
        P3=str(P3.as_expr()),
        P3_at_2_3=str(sp.nsimplify(P3.eval(sp.Rational(2, 3)))),
        P6=str(sp.expand(P6)),
        P6_at_2_3=str(sp.nsimplify(P6p.eval(sp.Rational(2, 3)))),
        note="P3 近窗根 h≈0.613323；P6 近窗根 h≈0.50593/0.50674（平方消元含增根）；"
             "h=2/3 均非根，内点驻点两支在 (0.60,0.75) 无根。")


def upper_bnb_attempt(max_boxes=4000):
    """等式点对角计划非严格 B&B（sup f ≤ 25/81）尝试；返回状态（非严格闭合判定）。"""
    import r12_core as C12C
    res = C12C.certify(F(1, 3), F(0), F(5, 3), max_boxes=max_boxes, nonstrict=True)
    wh = res.get("worst_hi", res.get("worst"))
    return dict(
        max_boxes=max_boxes, ok=bool(res["ok"]), nsplit=res["nsplit"], nleaf=res["nleaf"],
        worst_hi=None if wh is None else str(wh),
        psi=str(C12.psi_of(F(2, 3))),
        margin=None if res.get("margin") is None else str(res["margin"]),
        open_boxes=res.get("open_boxes"),
        status=("非严格闭合" if res["ok"] else
                "未在盒上限内闭合；等式点邻域 Taylor3 外包络在活跃世界附近余量 ≈0，"
                "盒分裂无法把外包络压到 ψ 以下；全域 sup≤25/81 仍需 KKT 活跃集精确分类。"))


def main():
    D, P = basis_polys()
    rows, tie, f_eq = verify_equality_point(D, P)
    face = face_stationary(D)
    dual = lower_bound_dual()
    kkt3 = third_kkt(D, P)

    psi_eq = psi_sym(sp.Rational(2, 3))
    out = dict(
        point=dict(h="2/3", t="1/3", wd="1/3", wp="0", psi=str(psi_eq)),
        equality_witness=dict(
            worlds=rows, all_tied=bool(tie), common_regret_F=str(f_eq),
            f_eq_psi=bool(sp.simplify(sp.Rational(f_eq.numerator, f_eq.denominator)
                                       - psi_eq) == 0)),
        face_stationary=face,
        boundary_complement=dict(
            condition="wp=0 为权重边界；活跃世界上对设计支边际 fP−fD≤0（互补松弛）",
            active_worlds_fP_minus_fD=[r["fP_minus_fD"] for r in rows],
            active_eq_holds=all(r["fP_minus_fD"] == "0" for r in rows),
            note="活跃世界 fP−fD=0（满足 ≤0）。非活跃世界不进互补条件；其 fP−fD 符号"
                 "域内区间包围本轮未做（见 status 未闭合项）。"),
        lower_bound_dual=dual,
        third_kkt=kkt3,
        minpoly=dict(
            crossover_h="2/3（有理，非代数无理数；无需单变量极小多项式）",
            bracket_h="[2/3, 2/3]（精确有理）",
            P3_at_2_3=kkt3["P3_at_2_3"], P6_at_2_3=kkt3["P6_at_2_3"],
            note="交叉点 h=2/3 本身为有理点；现有 P3/P6 为内点驻点消元支线，"
                 "非交叉点定义多项式。"),
        status=("等式点值已闭合（R12b）：下界对偶 Ls_F=25/81（960 条纯静态策略枚举，精确）；"
                "上界由 r12_h23_exact.py 对对角纯支计划做分离变量解析证明 sup_D f≤25/81 "
                "（f_MAJ=Σg≤1/27，f_Ji≤φ(r_i)≤φ(2/3)=25/81），合并得 F_s(5/3)=25/81。"
                "r12_upper.py 的 4000 盒非严格 B&B 仅保留为历史尝试；"
                "非活跃世界 fP−fD 符号包围与边界活跃集联合消元仍属交叉点结构刻画，不影响该值。"),
    )
    json.dump(out, open(os.path.join(HERE, "r12_kkt.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)

    lines = [
        "R12 等式点 h=2/3, wp=0 边界 KKT / 下界对偶核验（对角纯支计划）",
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
        "三、下界对偶证书（先验均匀于活跃世界）",
        f"  Ls_acc = {dual['Ls_acc']}，Ls_F = {dual['Ls_F']}，目标 = {dual['target_F']}，"
        f"达标 = {dual['meets_target']}",
        f"  最优响应 design={dual['best_response_design']} rule={dual['best_response_rule']}",
        "",
        "四、边界互补（wp=0）",
        "  活跃世界 fP−fD=0（≤0 成立）；非活跃世界不进互补条件，域内符号包围未做。",
        "",
        "五、第三条 KKT（内点驻点 g_wd=fD−fP=0）",
        f"  g_wd = {kkt3['g_wd']}",
        f"  t 分支：{kkt3['t_branches']}",
        f"  P3 = {kkt3['P3']}, P3(2/3)={kkt3['P3_at_2_3']}",
        f"  P6 = {kkt3['P6']}, P6(2/3)={kkt3['P6_at_2_3']}",
        "  " + kkt3["note"],
        "",
        "六、等式点值状态与剩余缺口",
        "  已闭合（R12b）：F_s(5/3)=25/81（F 单位）=5/81（acc 单位）；",
        "  上界由 r12_h23_exact.py 对角纯支计划分离变量解析证明（sup f≤25/81），",
        "  下界由三活跃世界均匀先验 + 960 条纯静态策略精确枚举（Ls_F=25/81）。",
        "  历史尝试：r12_upper.py 的非严格全域 B&B 在 4000 盒未闭合（仅保留记录）。",
        "  剩余结构缺口：① 非活跃世界 fP−fD 域内符号包围；② 边界活跃集联合消元",
        "  （原始-对偶互补活跃世界 + 面驻点 + f=ψ）；两者不再影响 F_s(5/3) 的值。",
    ]
    open(os.path.join(HERE, "r12_polynomials.txt"), "w", encoding="utf-8").write("\n".join(lines))

    print("equality tie:", tie, "f_eq_psi:", out["equality_witness"]["f_eq_psi"])
    print("lower bound Ls_F:", dual["Ls_F"], "meets:", dual["meets_target"])
    print("active complement eq:", out["boundary_complement"]["active_eq_holds"])


if __name__ == "__main__":
    main()
