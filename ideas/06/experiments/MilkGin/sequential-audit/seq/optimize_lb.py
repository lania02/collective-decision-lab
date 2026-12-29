# -*- coding: utf-8 -*-
"""探测：为下界证书挑选有理世界与权重（float 优化，非证书）。"""
import os, sys
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from seq_core import float_induction, Fraction

# 候选世界族（对称）：
# P:  (a,b,a) 的 3 个排列；Q: (d,d,d)；T: (e,e,f) 的 3 个排列
a, b = 0.30, 0.875
d = 0.075
e, f = 0.275, 0.85
worlds = [
    (a, b, a), (b, a, a), (a, a, b),
    (d, d, d),
    (e, e, f), (e, f, e), (f, e, e),
]

def L_from_params(alpha, beta, gamma):
    w = [alpha] * 3 + [beta] + [gamma] * 3
    s = sum(w)
    w = [x / s for x in w]
    L, _ = float_induction(worlds, w)
    return L

def neg(x):
    alpha, beta, gamma = x
    if min(x) < 0:
        return 1e9
    return -L_from_params(alpha, beta, gamma)

res = minimize(neg, [0.2467, 0.1184, 0.0472], method='Nelder-Mead',
               options={'xatol': 1e-10, 'fatol': 1e-10, 'maxiter': 20000})
alpha, beta, gamma = res.x
w = [alpha]*3 + [beta] + [gamma]*3
s = sum(w); w = [x/s for x in w]
print("opt alpha(P each)=%.6f beta(Q)=%.6f gamma(T each)=%.6f" % (alpha, beta, gamma))
print("normalized weights:", [round(x,6) for x in w])
print("L=%.8f" % (-res.fun))

# 与网格 LP 对偶支撑对照：用 0.025 网格跑 seq LP，取活跃世界
from probe_lp2 import make_worlds, solve_seq
R = make_worlds(0.025, 0.6)
v, reslp = solve_seq(R, 0.2, 'global4')
print("grid seq LP v =", v)
lam = np.clip(-reslp.ineqlin.marginals, 0, None)
order = np.argsort(-lam)
print("active worlds:")
for i in order[:12]:
    if lam[i] > 1e-6:
        print("  r=(%.4f,%.4f,%.4f) lambda=%.5f" % (R[i,0], R[i,1], R[i,2], lam[i]))
