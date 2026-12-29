# -*- coding: utf-8 -*-
"""Profile R(q): squarefreeness, mod-p factor degree distribution, value at q*."""
import json, os
from decimal import Decimal, getcontext
from modpoly import (mmod, mgcd, mderiv, mdivmod, distinct_degree, trim)

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "R_q.json")))["coeffs_low_to_high"]
print("deg R:", len(R) - 1)

for p in (65521, 65519, 32749):
    Rm = mmod(R, p)
    d = mderiv(Rm, p)
    g = mgcd(Rm, d, p)
    print(f"p={p}: gcd(R,R') degree = {len(g)-1}, squarefree={g==[1]}")
    sdf = distinct_degree(Rm, p)
    print("  distinct-degree:", [(k, len(g) - 1) for k, g in sdf])

# value at q* (400-digit)
getcontext().prec = 420
vals = open(os.path.join(HERE, "..", "..", "hp_values.txt")).read().split()
qstar = Decimal(vals[1])
# Horner
s = Decimal(0)
for c in reversed(R):
    s = s * qstar + Decimal(c)
print("R(q*) ~", f"{s:.3E}")
