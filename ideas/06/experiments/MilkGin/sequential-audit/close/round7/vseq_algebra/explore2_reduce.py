# -*- coding: utf-8 -*-
"""R7 探索 2：对称 strata 下化简 E，打印参数/世界梯度，判断驻点方程组结构。"""
import os, sys
from fractions import Fraction as F
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from explore_epoly import E_poly3, ACCX, Rvec, x, y, z, m, n, w

Es = [E_poly3(a) for a in range(4)]

# stratum A: diagonal (x,x,x)，chamber 0
xA = sp.symbols("xA")
E0A = sp.expand(Es[0].subs({x: xA, y: xA, z: xA}))
# stratum B: (t,t,s)，chamber 3
t, s = sp.symbols("t s")
E3B = sp.expand(Es[3].subs({x: t, y: t, z: s}))

print("=== Stratum A diagonal (x,x,x), chamber 0 ===")
print("E0A =", E0A)
print("dE0A/dx =", sp.expand(sp.diff(E0A, xA)))
print("dE0A/dm =", sp.expand(sp.diff(E0A, m)))
print("dE0A/dn =", sp.expand(sp.diff(E0A, n)))
print("dE0A/dw =", sp.expand(sp.diff(E0A, w)))

print("\n=== Stratum B (t,t,s), chamber 3 ===")
print("E3B =", E3B)
print("dE3B/dt =", sp.expand(sp.diff(E3B, t)))
print("dE3B/ds =", sp.expand(sp.diff(E3B, s)))
print("dE3B/dm =", sp.expand(sp.diff(E3B, m)))
print("dE3B/dn =", sp.expand(sp.diff(E3B, n)))
print("dE3B/dw =", sp.expand(sp.diff(E3B, w)))

# 参数线性度核对
for tag, E in (("E0A", E0A), ("E3B", E3B)):
    print(tag, "linear in m,n,w:", all(
        sp.Poly(E, q).degree(q) <= 1 for q in (m, n, w)))
