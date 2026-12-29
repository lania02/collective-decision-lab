# -*- coding: utf-8 -*-
"""Independent end-to-end verification (exact rational arithmetic + HP Decimal).

Chain:
  P=A_u B-A B_u, Q=A_q B-A B_q  (stationarity numerators)
  R(q)=Res_u(P,Q); R = (1-q)^15 (1-2q)^8 * g8(q) * g9(q), g9=minpoly(q*)
  S(q,V)=Res_u(P, V B - A); T(V)=Res_q(g9,S); T = c * m_V(V) * m27(V)
  m_V = irreducible factor of T whose root is V*.
"""
import json, os
from fractions import Fraction as F
from decimal import Decimal, getcontext
import sympy as sp
from polycore import build

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()
u, q, V = sp.symbols('u q V')

def to_expr(poly):
    e = sp.Integer(0)
    for (i, j), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * u**i * q**j
    return e

Ae, Be, Pe, Qe = map(to_expr, (A, B, P, Qpoly))

# ---- R1 factors (saved) ----
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]
x = sp.symbols('x')
f = sp.Poly.from_list(R1[::-1], x, domain=sp.ZZ)
fac = sp.factor_list(f, domain=sp.QQ)
gs = fac[1]
g8 = [gg for gg, _ in gs if gg.degree() == 8][0]
g9 = [gg for gg, _ in gs if gg.degree() == 9][0]
print("R1 factors:", [(gg.degree()) for gg, _ in gs], "content:", fac[0])
prod = sp.Poly(g8.as_expr() * g9.as_expr(), x, domain=sp.QQ)
print("g8*g9 == -R1:", prod == sp.Poly(-f.as_expr(), x, domain=sp.QQ))

# ---- T ----
H = V * Be - Ae
S = sp.resultant(Pe, H, u)
S = sp.Poly(sp.expand(S), q, V, domain=sp.QQ)
g9q = g9.subs(x, q)
T = sp.resultant(sp.Poly(g9q.as_expr(), q, domain=sp.QQ), S, q)
T = sp.Poly(sp.expand(T), V, domain=sp.QQ)
tfac = sp.factor_list(T, domain=sp.QQ)
print("T degree:", T.degree(), "factors:", [(gg.degree(), m) for gg, m in tfac[1]])

saved = json.load(open(os.path.join(HERE, "minpoly_V.json")))
mv = sp.Poly.from_list(saved["coeffs_low_to_high"][::-1], V, domain=sp.ZZ)
match = [gg for gg, _ in tfac[1]
         if sp.rem(gg.as_expr(), mv.as_expr(), V) == 0
         or sp.rem(mv.as_expr(), gg.as_expr(), V) == 0]
print("saved m_V appears in T factors:", bool(match), "matched deg:",
      [gg.degree() for gg in match])

# exact divisibility check
print("m_V | T:", sp.rem(T.as_expr(), mv.as_expr(), V) == 0)

# ---- HP residual ----
getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
ustar, qstar, Vstar = (Decimal(v) for v in vals)

def horner_desc(coeffs, val):
    s = Decimal(0)
    for c in coeffs:
        s = s * val + Decimal(c)
    return s

mv_desc = saved["coeffs_low_to_high"][::-1]
print("m_V desc:", mv_desc)
res = horner_desc(mv_desc, Vstar)
print("|m_V(V*)| =", f"{abs(res):.3E}")

# stationarity residual at (u*, q*)
def ev(poly, uu, qq):
    s = F(0)
    for (i, j), v in poly.items():
        s += v * uu**i * qq**j
    return s
# use Decimal eval via rational-free path
def evd(poly, uu, qq):
    s = Decimal(0)
    for (i, j), v in poly.items():
        s += Decimal(v.numerator) / Decimal(v.denominator) * uu**i * qq**j
    return s
print("|P(u*,q*)| ~", f"{abs(evd(P, ustar, qstar)):.2E}")
print("|Q(u*,q*)| ~", f"{abs(evd(Qpoly, ustar, qstar)):.2E}")
print("V* = A/B ~", f"{evd(A, ustar, qstar)/evd(B, ustar, qstar):.15f}")

# irreducibility
for p in (7, 19):
    red = mv.set_modulus(p)
    fl = sp.factor_list(red, modulus=p)
    print(f"mod {p}: lead%p={int(saved['coeffs_low_to_high'][-1]) % p} "
          f"deg={red.degree()} factors={[gg.degree() for gg, _ in fl[1]]}")

# primitive check
from math import gcd
g = 0
for c in saved["coeffs_low_to_high"]:
    g = gcd(g, abs(c))
print("content gcd:", g)
