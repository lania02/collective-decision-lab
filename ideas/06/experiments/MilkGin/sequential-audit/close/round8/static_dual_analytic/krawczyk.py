# -*- coding: utf-8 -*-
"""Krawczyk 隐函数唯一性：区间框 X 内证明 K(X) ⊂ int(X)，即唯一根。

Y = J(x0,h_c) 的浮点近似逆；J(X,h) 用 Fraction 区间扩张严格求值。
返回包含状态、收缩因子、盒宽。
"""
import os, sys, json
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)
import kkt_g  # noqa: E402
from ivutil import IV, iev  # noqa: E402

h, t, q0, q = kkt_g.h, kkt_g.t, kkt_g.q0, kkt_g.q
XV = (t, q0, q)


def krawczyk_point(regime, hf, radius=(0.02, 0.012, 0.012), h_iv=None):
    x0, sol = kkt_g.numeric_root(regime, hf)
    J0 = kkt_g.j_num(regime, x0, hf)
    Y = np.linalg.inv(J0)
    g0 = kkt_g.g_num(regime, x0, hf)
    c = np.array(x0) - Y @ g0

    if h_iv is None:
        h_iv = IV(hf, hf)
    X = [IV(x0[k] - radius[k], x0[k] + radius[k]) for k in range(3)]
    subs = {h: h_iv, t: X[0], q0: X[1], q: X[2]}

    Jsym = kkt_g.J_list(regime)
    Jiv = [[iev(Jsym[i][j], subs) for j in range(3)] for i in range(3)]

    # C = I - Y J(X)
    K = []
    widths = []
    in_box = []
    for i in range(3):
        Ci = []
        for k in range(3):
            acc = IV(F(1 if i == k else 0), F(1 if i == k else 0))
            for j in range(3):
                acc = acc - Y[i, j] * Jiv[j][k]
            Ci.append(acc)
        # K_i = c_i + sum_k C_ik (X_k - x0_k)
        Ki = IV(c[i], c[i])
        for k in range(3):
            d = X[k] - IV(x0[k], x0[k])
            Ki = Ki + Ci[k] * d
        K.append(Ki)
        widths.append(float(Ki.width()))
        in_box.append(X[i].strictly_contains(Ki))

    ok = all(in_box)
    contract = [widths[k] / float(X[k].width()) for k in range(3)]
    return dict(regime=regime, h=hf, x0=x0, radius=list(radius),
                inclusion=bool(ok), in_box=in_box,
                K=[[str(K[i].lo), str(K[i].hi)] for i in range(3)],
                X=[[str(X[i].lo), str(X[i].hi)] for i in range(3)],
                contraction=contract, cond=float(np.linalg.cond(J0)),
                g0_norm=float(np.linalg.norm(g0)))


if __name__ == "__main__":
    out = {}
    for regime, hs in [("I", [0.70, 0.72, 0.75, 0.76]),
                        ("II", [0.80, 0.85, 0.90, 1.0])]:
        out[regime] = {}
        for hf in hs:
            r = krawczyk_point(regime, hf)
            out[regime][str(hf)] = r
            print(f"[{regime}] h={hf} inclusion={r['inclusion']} "
                  f"contract={np.round(r['contraction'],3)} cond={r['cond']:.1f}")
