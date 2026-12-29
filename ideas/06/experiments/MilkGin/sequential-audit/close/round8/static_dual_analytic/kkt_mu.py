# -*- coding: utf-8 -*-
"""乘子形式 KKT 系统：未知 (t,q0,q,mu)，方程 F0=E_A-E_B=0，mu gA+(1-mu)gB=0（3 分量）。
对照 minor 形式，评估 Jacobian 条件数与区间梯度宽度。
"""
import os, sys
import numpy as np
import sympy as sp

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, R7)
import elim_report as er  # noqa: E402

h, t, q0, q, mu = sp.symbols("h t q0 q mu", real=True)
XV = (t, q0, q, mu)


def build(regime):
    a = er.build(regime)
    gA = [sp.diff(a["E_A"], v) for v in (t, q0, q)]
    gB = [sp.diff(a["E_B"], v) for v in (t, q0, q)]
    F = [a["diff"]] + [sp.simplify(mu * gA[i] + (1 - mu) * gB[i]) for i in range(3)]
    return dict(F=F, gA=gA, gB=gB, E_A=a["E_A"], E_B=a["E_B"])


def numeric_root(regime, hf, x0_guess):
    from scipy.optimize import least_squares
    b = build(regime)
    Fnum = [sp.lambdify((t, q0, q, mu), f.subs({h: hf}), "numpy") for f in b["F"]]

    def resid(x):
        return [float(f(*x)) for f in Fnum]

    starts = [x0_guess, [0.3, 0.06, 0.05, 0.5], [0.27, 0.09, 0.01, 0.68],
              [0.33, 0.05, 0.08, 0.45]]
    best = None
    for s in starts:
        res = least_squares(resid, x0=np.array(s), method="trf",
                            bounds=([0, 0, 0, 0], [hf, hf, 1, 1]),
                            ftol=1e-13, xtol=1e-13)
        if best is None or res.cost < best.cost:
            best = res
    return [float(v) for v in best.x], best.cost, best.fun


def j_num(regime, x, hf):
    b = build(regime)
    J = np.zeros((4, 4))
    for i, f in enumerate(b["F"]):
        for j, v in enumerate(XV):
            J[i, j] = float(sp.diff(f, v).subs({h: hf, t: x[0], q0: x[1], q: x[2], mu: x[3]}))
    return J


if __name__ == "__main__":
    guess = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
    for reg, hs in [("I", [0.70, 0.72, 0.75, 0.76]), ("II", [0.80, 0.85, 0.90, 1.0])]:
        for hf in hs:
            x, cost, fun = numeric_root(reg, hf, guess[reg])
            J = j_num(reg, x, hf)
            print(f"[{reg}] h={hf}: x={np.round(x,4)} cost={cost:.2e} cond={np.linalg.cond(J):.1f}")
