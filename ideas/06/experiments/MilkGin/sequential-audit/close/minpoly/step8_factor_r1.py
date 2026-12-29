# -*- coding: utf-8 -*-
"""Factor R1 over Q with sympy; locate factor containing q* by HP evaluation."""
import json, os
from decimal import Decimal, getcontext
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]
x = sp.symbols('x')
f = sp.Poly.from_list(R1[::-1], x, domain=sp.ZZ)
print("R1 degree:", f.degree())
fac = sp.factor_list(f, domain=sp.QQ)
print("content:", fac[0])
factors = fac[1]
print("num Q factors:", len(factors))

getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
qstar = Decimal(vals[1])

def eval_dec(poly, val):
    s = Decimal(0)
    for c in reversed(poly.all_coeffs()):
        s = s * val + Decimal(int(c))
    return s

report = []
for g, mult in factors:
    res = abs(eval_dec(g, qstar))
    report.append((g.degree(), mult, res, g.all_coeffs()))
    print(f"deg={g.degree():2d} mult={mult} |g(q*)|={res:.3E}")

report.sort(key=lambda t: t[2])
print("\nclosest factor:")
print(report[0][3])
json.dump([[int(c) for c in g.all_coeffs()] for g, _ in factors],
          open(os.path.join(HERE, "R1_factors_desc.json"), "w"))
