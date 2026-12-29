# -*- coding: utf-8 -*-
"""R9 探针 6：API 可用性测试：GF(p) 结式、factor_list(modulus=p)、Sturm 根数。"""
import sympy as sp

x, y = sp.symbols("x y")
# GF(p) resultant 测试
p = 7
P = sp.Poly(x**3 + 2*x + 1, x, domain=sp.GF(p))
Q = sp.Poly(x**2 - 3, x, domain=sp.GF(p))
try:
    R = sp.resultant(P, Q, x)
    print("GF resultant OK:", R)
except Exception as e:
    print("GF resultant err:", type(e).__name__, e)

# factor_list modulus
f = sp.Poly(x**5 + 2*x + 3, x, domain=sp.ZZ)
try:
    fl = sp.factor_list(f, modulus=7)
    print("factor_list(modulus) OK:", [(g.degree(), m) for g, m in fl[1]])
except Exception as e:
    print("factor_list modulus err:", type(e).__name__, e)

# Sturm 根数
g = sp.Poly(x**3 - 3*x + 1, x)
try:
    print("count_roots(0,1):", g.count_roots(0, 1))
    st = g.sturm()
    print("sturm len:", len(st))
except Exception as e:
    print("sturm err:", type(e).__name__, e)

# 二元 GF resultant
A = sp.Poly(x*y + 1, x, y, domain=sp.GF(7))
B = sp.Poly(y - x, x, y, domain=sp.GF(7))
try:
    R = sp.resultant(A, B, x)
    print("bivariate GF resultant OK:", R)
except Exception as e:
    print("bivariate GF resultant err:", type(e).__name__, e)
