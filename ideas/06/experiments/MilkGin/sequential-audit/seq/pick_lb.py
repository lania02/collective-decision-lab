# -*- coding: utf-8 -*-
"""为下界挑选有理世界族 + 小分母有理权重，精确归纳得 L（探测脚本）。"""
import os, sys
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from seq_core import backward_induction, float_induction

# 族 F2（对应 0.0125 网格 LP 对偶）：
# A: (h,l,l) 排列；B: (m,n,m) 排列；C: (q,q,q)
h, l = 69/80, 23/80
m, n = 24/80, 70/80
q = 5/80
worlds_f = [
    (h, l, l), (l, h, l), (l, l, h),
    (m, n, m), (n, m, m), (m, m, n),
    (q, q, q),
]
worlds_exact = [
    (Fraction(69, 80), Fraction(23, 80), Fraction(23, 80)),
    (Fraction(23, 80), Fraction(69, 80), Fraction(23, 80)),
    (Fraction(23, 80), Fraction(23, 80), Fraction(69, 80)),
    (Fraction(24, 80), Fraction(70, 80), Fraction(24, 80)),
    (Fraction(70, 80), Fraction(24, 80), Fraction(24, 80)),
    (Fraction(24, 80), Fraction(24, 80), Fraction(70, 80)),
    (Fraction(5, 80), Fraction(5, 80), Fraction(5, 80)),
]

# float 优化 3 权重（A each=alpha, B each=beta, C=gamma）
from scipy.optimize import minimize
def neg(x):
    alpha, beta, gamma = x
    if min(x) < 0:
        return 1e9
    w = [alpha]*3 + [beta]*3 + [gamma]
    s = sum(w); w = [z/s for z in w]
    L, _ = float_induction(worlds_f, w)
    return -L

res = minimize(neg, [0.1645, 0.1316, 0.1118], method='Nelder-Mead',
               options={'xatol': 1e-11, 'fatol': 1e-11, 'maxiter': 30000})
alpha, beta, gamma = res.x
print("opt alpha(A)=%.6f beta(B)=%.6f gamma(C)=%.6f  L=%.8f" % (alpha, beta, gamma, -res.fun))

tgt = (alpha, beta, gamma)
best = None
for D in range(100, 1501):
    ia, ib, ig = (round(tgt[0]*D), round(tgt[1]*D), round(tgt[2]*D))
    if ia <= 0 or ib <= 0 or ig <= 0:
        continue
    den = 3*ia + 3*ib + ig
    wa, wb, wg = Fraction(ia, den), Fraction(ib, den), Fraction(ig, den)
    weights = [wa]*3 + [wb]*3 + [wg]
    r = backward_induction(worlds_exact, weights)
    L = r['L']
    if best is None or L > best[0]:
        best = (L, D, ia, ib, ig, den, r)

L, D, ia, ib, ig, den, r = best
print("BEST D=%d ia=%d ib=%d ig=%d den=%d" % (D, ia, ib, ig, den))
print("alpha=%s beta=%s gamma=%s" % (Fraction(ia, den), Fraction(ib, den), Fraction(ig, den)))
print("L =", L, "=", float(L))
print("root_best:", r['root_best'], "node_best:", r['node_best'])
