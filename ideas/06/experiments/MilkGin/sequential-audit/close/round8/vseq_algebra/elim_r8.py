# -*- coding: utf-8 -*-
"""R8 步骤 1：消 m,n 与 λ，得到 xA,t,s 三方程；记录次数与字节规模。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        eA_m, eA_nw, eB_m, eB_nw, xA, t, s, m, n, lam)

t0 = time.time()

# 1) 由 gA_x, gB_t 解 m,n（线性 2x2）
def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)

A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
det = sp.factor(A.det())
mn = A.inv() * b
m_sol, n_sol = sp.simplify(mn[0]), sp.simplify(mn[1])
print("det(A) =", det)
print("m_sol =", m_sol)
print("n_sol =", n_sol)

# 2) 代入其余方程
sub_mn = {m: m_sol, n: n_sol}
G_s = sp.simplify(gB_s.subs(sub_mn))
Fn_sub = sp.simplify(F_n.subs(lam, sp.solve(F_m, lam)[0]).subs(sub_mn))
FV_sub = sp.simplify(F_V.subs(sub_mn))

for name, E in (("gB_s", G_s), ("F_n", Fn_sub), ("F_V", FV_sub)):
    num, den = sp.fraction(sp.together(E))
    P = sp.Poly(num, xA, t, s)
    print(f"\n{name}: 分子字节={len(str(num))} 次数 xA={P.degree(xA)} t={P.degree(t)} s={P.degree(s)}")
    print("  分子=", sp.factor(num))

# 3) 数值根核验代入残差
root = {xA: 0.0641943875, t: 0.2928314658, s: 0.8693176802,
        m: 0.0366787371, n: 0.5981640076}
for name, E in (("gA_x", gA_x), ("gB_t", gB_t), ("gB_s", gB_s),
                ("F_m", F_m), ("F_n", F_n), ("F_V", F_V)):
    print(f"  resid {name} =", float(abs(E.subs({**root, lam: 0.1133702531}))))
print("elapsed", round(time.time()-t0, 1), "s")
