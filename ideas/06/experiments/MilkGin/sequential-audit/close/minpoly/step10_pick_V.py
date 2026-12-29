# -*- coding: utf-8 -*-
"""Identify T factor at V*, primitive-normalize, save minpoly_V; verify HP eval."""
import json, os
from decimal import Decimal, getcontext
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
Tfac = json.load(open(os.path.join(HERE, "T_factors_desc.json")))
getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
Vstar = Decimal(vals[2])


def horner_desc(coeffs, val):
    s = Decimal(0)
    for c in coeffs:
        s = s * val + Decimal(c)
    return s


cands = []
for fac in Tfac:
    coeffs = [int(c) for c in fac]
    v = horner_desc(coeffs, Vstar)
    cands.append((abs(v), coeffs, v))
    print(f"deg {len(coeffs)-1}: |f(V*)|={abs(v):.3E}")

cands.sort(key=lambda t: t[0])
_, coeffs, v = cands[0]
print("picked degree", len(coeffs) - 1)

# primitive normalize over Z: gcd of coeffs, lead positive
from math import gcd
g = 0
for c in coeffs:
    g = gcd(g, abs(c))
prim = [c // g for c in coeffs]
if prim[0] < 0:
    prim = [-c for c in prim]
assert prim[0] > 0
print("content gcd:", g)
print("primitive desc:", prim)
asc = prim[::-1]
print("primitive asc :", asc)

# HP residual
res = horner_desc(prim, Vstar)
print("|m(V*)| =", f"{abs(res):.3E}")

json.dump({"degree": len(prim) - 1, "coeffs_desc": prim, "coeffs_low_to_high": asc},
          open(os.path.join(HERE, "minpoly_V.json"), "w"), indent=0)
with open(os.path.join(HERE, "minpoly_V.txt"), "w") as fh:
    for c in asc:
        fh.write(f"{c}\n")

# irreducibility check mod primes
x = sp.symbols('x')
mp = sp.Poly.from_list(prim, x, domain=sp.ZZ)
for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
    try:
        red = mp.set_modulus(p)
        irr = sp.factor_list(red, modulus=p)
        degs = [gg.degree() for gg, _ in irr[1]]
        print(f"mod {p}: factor degrees {degs} irreducible={degs == [mp.degree()]}")
    except Exception as e:
        print(f"mod {p}: skip {e}")
