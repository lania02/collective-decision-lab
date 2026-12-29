# -*- coding: utf-8 -*-
import json, os
from decimal import Decimal, getcontext
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]
x = sp.symbols('x')
f = sp.Poly.from_list(R1[::-1], x, domain=sp.ZZ)
fac = sp.factor_list(f, domain=sp.QQ)
g8, m8 = fac[1][0]
g9, m9 = fac[1][1]
print("g8 deg", g8.degree(), "g9 deg", g9.degree())
prod = sp.Poly(g8.as_expr() * g9.as_expr(), x, domain=sp.QQ)
prod = sp.Poly(prod, x, domain=sp.QQ)
print("product == f:", prod == f)
print("R1 coeffs:", R1)
print("g8:", g8.all_coeffs())
print("g9:", g9.all_coeffs())

getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
q = Decimal(vals[1])

def horner_desc(coeffs, val):
    s = Decimal(0)
    for c in coeffs:
        s = s * val + Decimal(c)
    return s

v8 = horner_desc([int(c) for c in g8.all_coeffs()], q)
v9 = horner_desc([int(c) for c in g9.all_coeffs()], q)
vR = horner_desc(R1[::-1], q)
print("v8=", f"{v8:.3E}")
print("v9=", f"{v9:.3E}")
print("vR=", f"{vR:.3E}")
print("v8*v9=", f"{v8*v9:.3E}")

# sympy high-precision eval
qs = sp.Float(vals[1], 1500)
print("sp v8=", sp.N(g8.eval(qs), 30))
print("sp v9=", sp.N(g9.eval(qs), 30))
print("sp vR=", sp.N(f.eval(qs), 30))
