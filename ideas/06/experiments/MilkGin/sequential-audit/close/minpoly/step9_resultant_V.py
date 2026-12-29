# -*- coding: utf-8 -*-
"""Exact elimination chain: S(q,V)=Res_u(P,H); T(V)=Res_q(g9,S); factor T."""
import json, os, time
from fractions import Fraction as F
import sympy as sp
from polycore import build, deg_u, deg_q

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()
u, q, V = sp.symbols('u q V')


def to_expr(poly):
    e = sp.Integer(0)
    for (i, j), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * u**i * q**j
    return e

Ae, Be, Pe, Qe = map(to_expr, (A, B, P, Qpoly))
print("P deg_u/q:", deg_u(P), deg_q(P), " Q:", deg_u(Qpoly), deg_q(Qpoly))

# g9 = q* factor (degree 9), ascending coeffs from debug
g9_desc = [34992, -247536, 760104, -1320192, 1416891, -962589, 405453, -97721, 10758, -157]
g9 = sp.Poly.from_list(g9_desc, q, domain=sp.ZZ)
print("g9 degree:", g9.degree())

H = V * Be - Ae
t0 = time.time()
S = sp.resultant(Pe, H, u)
print("Res_u(P,H) done, time", round(time.time() - t0, 1), "s")
S = sp.Poly(sp.expand(S), q, V, domain=sp.QQ)
print("S degrees q,V:", S.degree(q), S.degree(V))

t0 = time.time()
T = sp.resultant(sp.Poly(g9.as_expr(), q, domain=sp.QQ), S, q)
print("Res_q(g9,S) done, time", round(time.time() - t0, 1), "s")
T = sp.Poly(sp.expand(T), V, domain=sp.QQ)
print("T degree in V:", T.degree())
print("T coeffs:", [str(c) for c in T.all_coeffs()])

fac = sp.factor_list(T, domain=sp.QQ)
print("T content:", fac[0], " num factors:", len(fac[1]))
for gv, m in fac[1]:
    print("  deg", gv.degree(), "mult", m, "coeffs", [str(c) for c in gv.all_coeffs()])

json.dump([[str(c) for c in gv.all_coeffs()] for gv, _ in fac[1]],
          open(os.path.join(HERE, "T_factors_desc.json"), "w"))
json.dump([str(c) for c in T.all_coeffs()], open(os.path.join(HERE, "T_all_desc.json"), "w"))
