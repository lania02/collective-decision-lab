# -*- coding: utf-8 -*-
"""Appendix: u* minpoly; consolidated exact verification of the V minpoly."""
import json, os
from fractions import Fraction as F
from decimal import Decimal, getcontext
import sympy as sp
from polycore import build

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()
u, q = sp.symbols('u q')

def to_expr(poly):
    e = sp.Integer(0)
    for (i, j), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * u**i * q**j
    return e

Ae, Be, Pe, Qe = map(to_expr, (A, B, P, Qpoly))

# g9 (q* minpoly), ascending -> desc
g9_desc = [34992, -247536, 760104, -1320192, 1416891, -962589, 405453, -97721, 10758, -157]
g9 = sp.Poly.from_list(g9_desc, q, domain=sp.ZZ)

# u* minpoly: Res_q(g9, P(u,q))
Upoly = sp.resultant(g9.as_expr(), Pe, q)
Upoly = sp.Poly(sp.expand(Upoly), u, domain=sp.QQ)
ufac = sp.factor_list(Upoly, domain=sp.QQ)
print("U resultant degree:", Upoly.degree(), "factors:", [(gg.degree(), m) for gg, m in ufac[1]])

getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
ustar, qstar, Vstar = (Decimal(v) for v in vals)

def horner_desc(coeffs, val):
    s = Decimal(0)
    for c in coeffs:
        s = s * val + Decimal(c)
    return s

for gg, m in ufac[1]:
    cv = horner_desc([int(c) for c in gg.all_coeffs()], ustar)
    print(f"  u-factor deg {gg.degree()}: |f(u*)|={abs(cv):.3E}")

# pick closest u factor
best = min(ufac[1], key=lambda gm: abs(horner_desc([int(c) for c in gm[0].all_coeffs()], ustar)))
gu = best[0]
print("u* minpoly degree:", gu.degree())
print("u minpoly desc:", [str(c) for c in gu.all_coeffs()])

# q residual
qv = horner_desc(g9_desc, qstar)
print("|g9(q*)| =", f"{abs(qv):.3E}")

# V minpoly check
mv = json.load(open(os.path.join(HERE, "minpoly_V.json")))
asc = mv["coeffs_low_to_high"]
mp = sp.Poly.from_list(asc[::-1], sp.symbols('x'), domain=sp.ZZ)
print("m_V degree:", mp.degree(), "lead:", asc[-1], "const:", asc[0])
res = horner_desc(asc[::-1], Vstar)
print("|m_V(V*)| =", f"{abs(res):.3E}")

# irreducibility proof primes
for p in (7, 19):
    red = mp.set_modulus(p)
    fl = sp.factor_list(red, modulus=p)
    lead = int(asc[-1]) % p
    print(f"mod {p}: lead%p={lead} factors={[gg.degree() for gg,_ in fl[1]]}")

# save appendix polys
json.dump({"g9_desc": g9_desc,
           "u_minpoly_desc": [str(c) for c in gu.all_coeffs()]},
          open(os.path.join(HERE, "minpoly_uq.json"), "w"), indent=0)

# derivative bound on [0, 0.2] for root-error estimate
x = sp.symbols('x')
mpd = sp.diff(mp.as_expr(), x)
print("m_V'(x) =", sp.expand(mpd))
