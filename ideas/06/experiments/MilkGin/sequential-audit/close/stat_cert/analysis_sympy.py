import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""分析用（不进最终运行时）：sympy 求梯度驻点，判断根的性质与个数。"""
import sys, os
from fractions import Fraction as F
import sympy as sp
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as spoly

M = F(369,10000); N = F(11963,20000)
r1, r2, r3 = sp.symbols('r1 r2 r3')
R = [r1, r2, r3]

def to_sym(p):
    e = 0
    for (i,j,k), v in p.items():
        e += sp.Rational(str(v)) * r1**i * r2**j * r3**k
    return sp.expand(e)

for a in range(4):
    p = spoly.E_poly(a, M, N)
    E = to_sym(p)
    g = [sp.diff(E, ri) for ri in R]
    print(f"\n=== chamber {a} ===")
    print("E =", E)
    print("g1 =", sp.expand(g[0]))
    print("g2 =", sp.expand(g[1]))
    print("g3 =", sp.expand(g[2]))
    sol = sp.solve(g, [r1, r2, r3], dict=True)
    print("symbolic roots:", len(sol))
    for s in sol:
        print("  ", {k: sp.simplify(v) for k, v in s.items()})
