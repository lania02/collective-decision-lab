# -*- coding: utf-8 -*-
"""R7 KKT 绑定系统：符号多项式、次数、数值根隔离（代数曲线刻画）。

固定 h，族内 max-min 的两个活动轨道 A,B 满足：
  F0 = E_A - E_B = 0                （轨道绑定）
  M_ij = gA_i gB_j - gA_j gB_i = 0  （梯度平行，i<j，2 独立）
内部分量去掉平凡因子 q=0、q=1（纯轨道 / 满权退化线）。
本脚本导出符号多项式与次数；在各样本 h 上用多起点最小二乘隔离可行箱内实根，
并与族内连续优化对照。未做单变量 resultant 消元（高次，explosion），标 [未闭合]。
"""
import os, sys, json
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import fast_eval  # noqa: E402

h, t, q0, q = sp.symbols("h t q0 q", real=True)

REGIME_RULES = {
    "I": ((3, 2, 1, 0), (0, 2, 1, 0)),
    "II": ((3, 2, 1, 1), (0, 2, 1, 1)),
}
REGIME_H = {"I": [0.70, 0.72, 0.75, 0.76], "II": [0.80, 0.85, 0.90, 1.00]}


def build(regime):
    rules = REGIME_RULES[regime]
    WORLDS = [[h, t, t], [t, h, t], [t, t, h], [q0, q0, q0]]

    def probs(d):
        k, l = d; out = []
        for r in WORLDS:
            if k == l:
                ri = r[k]; out.append([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2])
            else:
                ri, rj = r[k], r[l]
                out.append([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj])
        return out

    R = sp.Matrix([[2*h-1, 0, 2*h-2*t, 2*h-2*t],
                   [2*h-1, 2*h-2*t, 0, 2*h-2*t],
                   [2*h-1, 2*h-2*t, 2*h-2*t, 0],
                   [0, 1-2*q0, 1-2*q0, 1-2*q0]])

    def E(rule):
        P = probs((0, 1)); e = sp.Integer(0)
        for w in range(3):
            for o in range(4):
                e += (1 - q) / 3 * P[w][o] * R[w, rule[o]]
        for o in range(4):
            e += q * P[3][o] * R[3, rule[o]]
        return sp.expand(sp.simplify(e))

    E_A, E_B = E(rules[0]), E(rules[1])
    diff = sp.simplify(E_A - E_B)
    gA = [sp.diff(E_A, v) for v in (t, q0, q)]
    gB = [sp.diff(E_B, v) for v in (t, q0, q)]
    minors = [sp.simplify(gA[i] * gB[j] - gA[j] * gB[i])
              for i in range(3) for j in range(i + 1, 3)]
    return dict(diff=diff, minors=minors, E_A=E_A, E_B=E_B)


def strip_trivial(p):
    fac = sp.factor_list(p)
    keep = [f ** m for f, m in fac[1] if f not in (q, q - 1)]
    return sp.Mul(*keep) if keep else sp.Integer(0)


def solve_system(regime, hf):
    a = build(regime)
    fdiff = sp.lambdify((t, q0, q), a["diff"].subs({h: hf}), "numpy")
    fmins = [sp.lambdify((t, q0, q), strip_trivial(m).subs({h: hf}), "numpy")
             for m in a["minors"]]

    def resid(x):
        tt, q00, qq = x
        return [float(fdiff(tt, q00, qq))] + [float(fm(tt, q00, qq)) for fm in fmins]

    o = fast_eval.optimize(hf)
    starts = [[o["t"], o["q0"], o["q"]], [0.3, 0.08, 0.05], [0.32, 0.05, 0.1]]
    best = None
    for s in starts:
        r = least_squares(resid, s, bounds=([0, 0, 0], [hf, hf, 1]),
                          method="trf", x_scale=[0.3, 0.1, 0.1], ftol=1e-12, xtol=1e-12)
        if best is None or r.cost < best.cost:
            best = r
    x = [float(v) for v in best.x]
    return dict(x=x, cost=float(best.cost), residual=[float(v) for v in best.fun],
                reference=dict(t=o["t"], q0=o["q0"], q=o["q"], L=o["L"]))


def main():
    out = {"note": "代数曲线：(t,q0,q) 为下述固定多项式组在给定 h 的可行箱内实根；单变量 resultant 未取得 [未闭合]",
           "system": {}, "roots": {}}
    for regime, rules in REGIME_RULES.items():
        a = build(regime)
        out["system"][regime] = dict(
            rules={"A": list(rules[0]), "B": list(rules[1])},
            F0=str(a["diff"]),
            minors=[str(m) for m in a["minors"]],
            degrees=dict(F0=int(sp.total_degree(a["diff"])),
                         minors=[int(sp.total_degree(m)) for m in a["minors"]]))
        out["roots"][regime] = {}
        for hf in REGIME_H[regime]:
            sol = solve_system(regime, hf)
            out["roots"][regime][str(hf)] = sol
            print(f"[{regime}] h={hf}: x={np.round(sol['x'],5)} cost={sol['cost']:.2e} "
                  f"ref={np.round([sol['reference']['t'],sol['reference']['q0'],sol['reference']['q']],5)}")

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "elim_report.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
