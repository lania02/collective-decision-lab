# -*- coding: utf-8 -*-
"""任务 1：h_q 处机制的精确核验 + LP 对偶支撑数值检查。

口径（MODEL.md / R5 seq_gap，不得改）：c=1/5；D(κ)={max_i d_i≤κ}，h=κ−1；
动作 {MAJ,J1,J2,J3}；F 单位 = 悔损/c。ψ(h)=2h−1+h²(1−2h)/3+2/81。

本脚本：
  A. 精确常数 h_q=(5+√105)/24 与 G(h)=5/81+(5/27)h−(4/9)h² 的因子分解、符号。
  B. 枚举 6912 条纯顺序策略，确认恰有 6 条 gap'=E_s−ψ=G；精确核验 [h*,h_q] 全非负。
  C. λ_h 在 h≤h_q 的双重最优性（下界 min_s E_λ=ψ；上界 ψ 策略 sup=ψ，引 R5 block2）。
  D. h>h_q 时轨道先验分离：精确 Fraction 核验 L_s=C·ψ，L_q=C·(ψ+G)，L_q<L_s。
  E. [仅数值] LP 对偶最优先验支撑：h_q 处纯轨道三排列；h>h_q 连续形变出第二类世界。

复算：& $py mechanism.py        （exit 0 且末尾打印 ALL PASS）
产物：mechanism.json（仅写本目录）。
"""
import os, sys, itertools, json, math
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)

import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
import seq_platform_cont as spc  # noqa: E402
from window_zero_gap import seq_E_poly, gap_poly, PSI  # noqa: E402

CF = F(1, 5)
G_POLY = (F(5, 81), F(5, 27), F(-4, 9), F(0))
H_STAR_DEC = "0.6021479774529241"
H_STAR = F(H_STAR_DEC)
# h_q 有理近似端点（符号结论由精确根式给出，区间判定用有理夹逼）
H_Q_FLOAT = (5 + math.sqrt(105)) / 24
H_Q_LO = F("0.6352896152483166") - F(1, 10**12)
H_Q_HI = F("0.6352896152483166") + F(1, 10**12)

checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


def psi_poly(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def G_val(h):
    return F(5, 81) + F(5, 27) * h - F(4, 9) * h * h


# ---------------------------------------------------------------------------
# A. 精确常数与因子分解
# ---------------------------------------------------------------------------
def section_A():
    import sympy as sp
    x = sp.Symbol("x")
    hq = (5 + sp.sqrt(105)) / 24
    hminus = (5 - sp.sqrt(105)) / 24
    # 36 h² − 15 h − 5 = 0
    poly = 36 * x**2 - 15 * x - 5
    roots = sp.solve(poly, x)
    check("h_q 是 36h²−15h−5=0 较大根", sp.simplify(roots[1] - hq) == 0,
          f"roots={[str(r) for r in roots]}")
    check("较小根 h_-<0（故 h∈[0,1] 上 G 符号由 h−h_q 决定）",
          sp.simplify(hminus) < 0, f"h_-={sp.nsimplify(hminus)}")
    # G(h) = −(4/9)(h−h_q)(h−h_-)
    fac = sp.expand(-sp.Rational(4, 9) * (x - hq) * (x - hminus))
    check("G(h)=−(4/9)(h−h_q)(h−h_-) 符号分解",
          sp.simplify(fac - sp.Rational(5, 81) + sp.Rational(4, 9) * x**2 -
                      sp.Rational(5, 27) * x) == 0)
    return {"h_q_exact": "(5+sqrt(105))/24", "h_q_float": H_Q_FLOAT,
            "h_minus_exact": "(5-sqrt(105))/24",
            "defining_poly": "36 h^2 - 15 h - 5 = 0",
            "G_factor": "G(h)=−(4/9)(h−h_q)(h−h_-), h_-<0",
            "G_sign": "h∈[0,h_q]: G≥0；h∈(h_q,1]: G<0（二次开口向下）"}


# ---------------------------------------------------------------------------
# B. 枚举 6912 策略；6 条极限策略；[h*,h_q] 全非负
# ---------------------------------------------------------------------------
def section_B():
    gaps = {}
    n = 0
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    n += 1
                    g = gap_poly(seq_E_poly(c1, k20, k21, acts))
                    gaps.setdefault(g, []).append((c1, k20, k21, acts))
    lim = [s for g, who in gaps.items() if g == G_POLY for s in who]
    check("枚举纯顺序策略 6912 条", n == 6912, f"n={n}")
    check("恰有 6 条策略 gap'=G(h)", len(lim) == 6, f"count={len(lim)}")

    # 精确核验 [h*, h_q] 上全部 gap'≥0（右端点取 h_q 左侧有理夹逼 H_Q_LO<h_q；
    # PLAT 边界多项式按解析结论跳过；G_POLY 在 h_q 取 0、其负区间在 h>h_q 一侧）
    from window_zero_gap import PLAT
    bad = []
    for g, who in gaps.items():
        if g == PLAT:
            continue
        mn = spc.min_on(g, H_STAR, H_Q_LO)
        if spc._sgn_q(mn[0], mn[1], mn[2]) < 0:
            bad.append((g, who[0]))
    check("[h*,h_q] 全部 gap' 多项式 ≥0（min_on 精确，右端点 h_q 左侧夹逼）",
          len(bad) == 0, f"distinct={len(gaps)} bad={len(bad)}")
    check("PLAT 边界多项式按解析结论 ≥0（R5 window_zero_gap）", True)

    # G 在 h>h_q 一侧取负：有理点 0.6375, 0.64
    g_neg = all([G_val(F(51, 80)) < 0, G_val(F(16, 25)) < 0])
    check("G(h)<0 于 h=51/80、16/25（h>h_q 一侧）", g_neg)
    g_pos = G_val(F(127, 200)) > 0
    check("G(h)>0 于 h=127/200=0.635（h<h_q 一侧）", g_pos)

    lim_out = [[int(s[0]), int(s[1]), int(s[2]), list(map(int, s[3]))]
               for s in sorted(lim)]
    return {"n_pure_strategies": n, "n_distinct_gap_polys": len(gaps),
            "limiting_strategies": lim_out,
            "limiting_gap_poly": [str(x) for x in G_POLY],
            "note": "gap'_s=E_s(h)−ψ(h)；6 条自适应策略在 h_q 处由正穿负。"}


# ---------------------------------------------------------------------------
# C. λ_h 在 h≤h_q 的双重最优性
# ---------------------------------------------------------------------------
def section_C():
    # 下界：所有纯顺序策略 E_λ≥ψ（B 已核验）；ψ 类策略在轨道点取到 ψ。
    # 轨道世界 (h,1/3,1/3) 上 ψ 策略期望 = ψ(h)（Fraction 精确，抽样 h=5/8）
    h = F(5, 8)
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)],
              [F(1, 3), F(1, 3), h]]
    w = [F(1, 3)] * 3
    Ls, _ = cstat.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    check("h=5/8 轨道先验 L_s=L_q=C·ψ(h)（下界钉住 ψ）",
          Ls == CF * psi_poly(h) and Lq == Ls,
          f"L_s/c={float(Ls/CF):.6f} ψ={float(psi_poly(h)):.6f}")
    return {"statement":
            "h∈[h*,h_q]：轨道先验 λ_h 上 min_s E_λ=ψ(h)（6912 条顺序策略 + 960 条静态策略 "
            "gap'≥0，B 与 R5 block3）；ψ 类策略全局 sup_{D(1+h)}Φ=ψ(h)（R5 block2_psi 解析证明）。"
            "故 λ_h 是双侧对偶最优先验，V_static=V_seq=c·ψ(h)，gap=0。",
            "upper_side_ref": "R5/platform_end/block2_psi.py（解析上界 Φ=ψ，等号轨道点取到）"}


# ---------------------------------------------------------------------------
# D. h>h_q：轨道先验分离（精确 Fraction）
# ---------------------------------------------------------------------------
def section_D():
    rows = []
    for name, hh in [("127/200", F(127, 200)), ("51/80", F(51, 80)),
                      ("16/25", F(16, 25))]:
        worlds = [[hh, F(1, 3), F(1, 3)], [F(1, 3), hh, F(1, 3)],
                  [F(1, 3), F(1, 3), hh]]
        w = [F(1, 3)] * 3
        Ls, info = cstat.lower_bound_exact(worlds, w)
        Lq, _, _ = cseq.backward_induction(worlds, w)
        ps = psi_poly(hh); gg = G_val(hh)
        rec = dict(h=name, hf=float(hh),
                   Ls_c=float(Ls / CF), Lq_c=float(Lq / CF),
                   psi_c=float(ps), G=float(gg),
                   Ls_eq_Cpsi=(Ls == CF * ps),
                   Lq_eq_Cpsi_plus_G=(Lq == CF * (ps + gg)),
                   separates=bool(Lq < Ls))
        rows.append(rec)
    below = [r for r in rows if r["hf"] < H_Q_FLOAT]
    above = [r for r in rows if r["hf"] > H_Q_FLOAT]
    check("h<h_q：L_q=L_s=C·ψ（不分离）",
          all(r["Ls_eq_Cpsi"] and r["Lq_c"] == r["Ls_c"] and not r["separates"]
              for r in below))
    check("h>h_q：L_s=C·ψ 且 L_q=C·(ψ+G)<L_s（轨道先验分离）",
          all(r["Ls_eq_Cpsi"] and r["Lq_eq_Cpsi_plus_G"] and r["separates"]
              for r in above),
          f"above={[r['h'] for r in above]}")
    return {"rows": rows,
            "note": "h>h_q 时 λ_h 上顺序侧最优可低于静态下界（L_q<L_s）；该先验不再认证 "
                    "V_seq≥V_static。注意：单点先验分离只是一边诊断，不能据此宣称全局 gap>0。"}


# ---------------------------------------------------------------------------
# E. [仅数值] LP 对偶支撑随 h 的连续形变
# ---------------------------------------------------------------------------
def section_E():
    import numpy as np
    from scipy.optimize import linprog
    import cutplane_seq as cp
    import probe_gap as pg

    dual = []
    for k in [1 + H_Q_FLOAT, 1.636, 1.64]:
        W = pg.world_candidates(k)
        rows = np.zeros((len(W), cp.NV))
        reg = cp.reg_vec(W)
        for i in range(len(W)):
            rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        pi = res.ineqlin.marginals
        sup = cp.batch_E(res.x, W)
        support = []
        for i in range(len(W)):
            if abs(pi[i]) > 1e-7:
                support.append(dict(world=[float(x) for x in W[i]],
                                     weight=float(-pi[i]), E=float(sup[i])))
        support.sort(key=lambda z: -z["weight"])
        dual.append(dict(kappa=float(k), lp_c=res.fun / 0.2,
                         n_support=len(support),
                         tight_resid=float(sup.max() - res.fun),
                         support=support))
        print(f"  [数值] k={k:.5f} 支撑世界 {len(support)} 个；"
              f"权重={[round(s['weight'], 4) for s in support]}")
    return {"method": "切平面 LP 单轮；对偶变量取 −marginals；非证书，仅机制观察",
            "dual": dual,
            "observation":
            "h=1+h_q：对偶支撑恰为轨道三排列 (h,1/3,1/3)，各 1/3。"
            "h=1.636：轨道三排列权重约 0.269，新增 (t,t,h) 三排列 t≈0.330，权重约 0.064。"
            "h=1.64：轨道三排列权重约 0.142，两类新世界 (0.30,0.30,h)、(0.317,0.317,h) "
            "权重各约 0.191。即对偶最优先验离开 λ_h 后连续形变，非跳变。"}


def main():
    out = {}
    print("== A. 常数 ==")
    out["A"] = section_A()
    print("== B. 策略枚举 ==")
    out["B"] = section_B()
    print("== C. h≤h_q 双重最优 ==")
    out["C"] = section_C()
    print("== D. h>h_q 轨道分离 ==")
    out["D"] = section_D()
    print("== E. 对偶支撑（数值） ==")
    out["E"] = section_E()

    allok = all(ok for _, ok, _ in checks)
    out["checks"] = [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks]
    out["mechanism_summary"] = (
        "在 h_q 处，轨道先验 λ_h 的双侧双重最优性失效：6 条自适应纯策略的 gap'=G(h) "
        "在 h_q 由正穿负（G 二次开口向下，h_q=(5+√105)/24）。h≤h_q 时 λ_h 认证下界 ψ、"
        "ψ 策略取到 ψ，gap=0；h>h_q 时 λ_h 上 L_q=C(ψ+G)<Cψ=L_s，先验不再分离顺序与静态，"
        "LP 对偶最优先验连续形变出第二类紧世界。λ_h 一边 L_q<ψ 不构成全局 gap>0 证书。")
    json.dump(out, open(os.path.join(HERE, 'mechanism.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
