# -*- coding: utf-8 -*-
"""R10 探查 4：最紧策略 y-展开多项式次数/系数结构 + 二分细分松弛对比。"""
import os, sys
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid, family_r9 as fm, fast_eval, policy_E as pe  # noqa: E402
from ivutil import IV, iev  # noqa: E402
import sympy as sp

GUESSES = {"II": [0.31, 0.05, 0.09, 0.55]}
RADIUS = (0.0005, 0.00025, 0.0003, 0.0025)
DH = 0.005
_Y = sp.symbols("yh yt yq0 yq", real=True)

hf = 0.80
xf, _, _ = kkt_mu.numeric_root("II", hf, GUESSES["II"])
h0, x0 = rigid.exact_root(hf, xf)
h_iv = IV(hf - DH, hf + DH)
fam = fast_eval.optimize(hf)
Lc = fam["L"]
m = {rigid.h: h_iv.center(), fm.VV[0]: x0[0], fm.VV[1]: x0[1], fm.VV[2]: x0[2]}

target = ((0, 1), (0, 2, 1, 0))
for d, rule, e in pe.all_E():
    if d == target[0] and tuple(rule) == target[1]:
        ey = fm._y_expand(e, m)
        print("target E y-poly:")
        print(sp.expand(ey))
        print("degrees:", [(str(k), v) for k, v in sp.Poly(ey, *_Y).as_dict().items()])
        break

# 二分细分：对该策略在 1/2/3 层细分盒上取 min lo
def eval_on_box(h_lo, h_hi, t_lo, t_hi, q0_lo, q0_hi, q_lo, q_hi, ey):
    subs = {_Y[0]: IV(h_lo, h_hi), _Y[1]: IV(t_lo, t_hi),
            _Y[2]: IV(q0_lo, q0_hi), _Y[3]: IV(q_lo, q_hi)}
    return iev(ey, subs)

X = [IV(x0[k]-F(RADIUS[k]), x0[k]+F(RADIUS[k])) for k in range(3)]
hb = h_iv
m_h, m_t, m_q0, m_q = m[rigid.h], m[fm.VV[0]], m[fm.VV[1]], m[fm.VV[2]]
for level in [0, 1, 2, 3]:
    n = 2 ** level
    lo_min = None
    for ih in range(n):
        h_lo = hb.lo + (hb.hi-hb.lo)*ih/n - m_h
        h_hi = hb.lo + (hb.hi-hb.lo)*(ih+1)/n - m_h
        for it in range(n):
            t_lo = X[0].lo + (X[0].hi-X[0].lo)*it/n - m_t
            t_hi = X[0].lo + (X[0].hi-X[0].lo)*(it+1)/n - m_t
            for iq0 in range(n):
                q0_lo = X[1].lo + (X[1].hi-X[1].lo)*iq0/n - m_q0
                q0_hi = X[1].lo + (X[1].hi-X[1].lo)*(iq0+1)/n - m_q0
                for iq in range(n):
                    q_lo = X[2].lo + (X[2].hi-X[2].lo)*iq/n - m_q
                    q_hi = X[2].lo + (X[2].hi-X[2].lo)*(iq+1)/n - m_q
                    iv = eval_on_box(h_lo, h_hi, t_lo, t_hi, q0_lo, q0_hi, q_lo, q_hi, ey)
                    lo_min = iv.lo if lo_min is None else min(lo_min, iv.lo)
    print(f"level {level}: subbox min lo={float(lo_min):.6f} slack={float(lo_min-Lc):+.6f}")
