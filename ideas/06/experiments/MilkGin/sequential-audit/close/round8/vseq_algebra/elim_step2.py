# -*- coding: utf-8 -*-
"""R8 步骤 2：F_n 的 H 对 xA 线性 ⇒ 解 xA(t,s)；代入 G_s, F_V，得 (t,s) 两式。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

t0 = time.time()

def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)

A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}

lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
# 去掉边界因子 (xA-1)(2xA-1)
fac = sp.factor_list(Fn_num)[1]
H = None
for f, mult in fac:
    if f not in (xA - 1, 2*xA - 1):
        H = f
print("H factors:", [(str(f), mult) for f, mult in fac])

Hexpr = sp.collect(H, xA)
c1 = Hexpr.coeff(xA)
c0 = sp.expand(Hexpr.subs(xA, 0))
xA_sol = sp.simplify(-c0 / c1)
print("\nxA_sol =", xA_sol)
print("c1 字节=", len(str(c1)), "c0 字节=", len(str(c0)))

sub = {**sub_mn, xA: xA_sol}
Gs = sp.simplify(gB_s.subs(sub))
FV = sp.simplify(F_V.subs(sub))
for name, E in (("G_s", Gs), ("F_V", FV)):
    num, den = sp.fraction(sp.together(E))
    P = sp.Poly(num, t, s)
    print(f"\n{name}: 分子字节={len(str(num))} 次数 t={P.degree(t)} s={P.degree(s)}")
    print("  因子:", [(str(f), mult) for f, mult in sp.factor_list(num)[1]])

# 数值核验
root = {t: 0.2928314658, s: 0.8693176802}
for name, E in (("G_s", Gs), ("F_V", FV)):
    print(f"  resid {name} =", float(abs(E.subs(root))))
print("elapsed", round(time.time()-t0, 1), "s")
