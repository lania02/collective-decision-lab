# -*- coding: utf-8 -*-
"""排查 Res_s(R1,R2) 为常数的原因：gcd、公共因子、换消元方向。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (gA_x, gB_t, gB_s, F_m, F_n, F_V, xA, t, s, m, n, lam)

def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)
A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [f for f, _ in fac if f not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
FV_num, _ = sp.fraction(sp.together(F_V.subs(sub_mn)))

R1 = sp.resultant(H, Gs_num, xA)
R2 = sp.resultant(H, FV_num, xA)
print("R1 =", R1)
print("R2 =", R2)
g = sp.gcd(sp.Poly(R1, t, s), sp.Poly(R2, t, s))
print("gcd Poly =", g.as_expr())

for var in (s, t):
    R = sp.resultant(R1, R2, var)
    print(f"\nRes_{var}(R1,R2) =", R, " bytes=", len(str(R)))

# 直接在 raw 三式上：先 Gs/FV 消 t，再与 H 消 xA
Rt = sp.resultant(Gs_num, FV_num, t)
print("\nRes_t(Gs,FV):", sp.factor_list(sp.expand(Rt))[1][:5])
