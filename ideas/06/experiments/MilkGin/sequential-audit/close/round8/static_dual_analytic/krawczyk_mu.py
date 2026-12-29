# -*- coding: utf-8 -*-
"""乘子形式 KKT 系统的 Krawczyk 唯一性检验（4 变量 t,q0,q,mu）。"""
import os, sys
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)
import kkt_mu  # noqa: E402
from ivutil import IV, iev  # noqa: E402

h, t, q0, q, mu = kkt_mu.h, kkt_mu.t, kkt_mu.q0, kkt_mu.q, kkt_mu.mu
XV = (t, q0, q, mu)


def j_sym(regime):
    b = kkt_mu.build(regime)
    return [[sp_diff(f, v) for v in XV] for f in b["F"]]


def sp_diff(f, v):
    import sympy as sp
    return sp.diff(f, v)


def krawczyk(regime, hf, x0, radius, h_iv=None):
    J0 = kkt_mu.j_num(regime, x0, hf)
    Y = np.linalg.inv(J0)
    # G(x0)
    b = kkt_mu.build(regime)
    subs0 = {h: hf, t: x0[0], q0: x0[1], q: x0[2], mu: x0[3]}
    g0 = np.array([float(f.subs(subs0)) for f in b["F"]])
    c = np.array(x0) - Y @ g0

    if h_iv is None:
        h_iv = IV(hf, hf)
    X = [IV(x0[k] - radius[k], x0[k] + radius[k]) for k in range(4)]
    subs = {h: h_iv, t: X[0], q0: X[1], q: X[2], mu: X[3]}

    Jsym = j_sym(regime)
    Jiv = [[iev(Jsym[i][j], subs) for j in range(4)] for i in range(4)]

    K, widths, in_box = [], [], []
    for i in range(4):
        Ci = []
        for k in range(4):
            acc = IV(F(1 if i == k else 0), F(1 if i == k else 0))
            for j in range(4):
                acc = acc - Y[i, j] * Jiv[j][k]
            Ci.append(acc)
        Ki = IV(c[i], c[i])
        for k in range(4):
            d = X[k] - IV(x0[k], x0[k])
            Ki = Ki + Ci[k] * d
        K.append(Ki)
        widths.append(float(Ki.width()))
        in_box.append(X[i].strictly_contains(Ki))
    ok = all(in_box)
    contract = [widths[k] / float(X[k].width()) for k in range(4)]
    return dict(inclusion=bool(ok), in_box=in_box, contraction=contract,
                K=[[str(K[i].lo), str(K[i].hi)] for i in range(4)],
                X=[[str(X[i].lo), str(X[i].hi)] for i in range(4)],
                cond=float(np.linalg.cond(J0)), g0_norm=float(np.linalg.norm(g0)))


if __name__ == "__main__":
    guess = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
    for reg, hs in [("I", [0.72, 0.75, 0.76]), ("II", [0.80, 0.85, 0.90, 1.0])]:
        for hf in hs:
            x, _, _ = kkt_mu.numeric_root(reg, hf, guess[reg])
            for r in [(0.006, 0.003, 0.004, 0.03), (0.003, 0.0015, 0.002, 0.015)]:
                res = krawczyk(reg, hf, x, r)
                print(f"[{reg}] h={hf} r={r} incl={res['inclusion']} "
                      f"contract={np.round(res['contraction'],3)} cond={res['cond']:.1f}")
