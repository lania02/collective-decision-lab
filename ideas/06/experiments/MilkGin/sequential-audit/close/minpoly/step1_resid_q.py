# -*- coding: utf-8 -*-
"""Step 1: exact R(q) = Res_u(P, Q), via exact Fraction evaluation at integer
nodes + Newton divided-difference interpolation (rational reconstruction),
verified against extra integer nodes. Saves primitive integer coefficients.
"""
import json, os
from math import factorial
from fractions import Fraction as F
from polycore import (build, as_u, resultant_univ, frac_to_primitive,
                      deg_u, deg_q)

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()
print("deg_u P,Q:", deg_u(P), deg_u(Qpoly), " deg_q P,Q:", deg_q(P), deg_q(Qpoly))
print("nonzero P,Q:", len(P), len(Qpoly))

N = 80
DP, DQ = deg_u(P), deg_u(Qpoly)
ys = [resultant_univ(as_u(P, F(k)), as_u(Qpoly, F(k)), DP, DQ) for k in range(N)]
print("first samples:", [str(y)[:40] for y in ys[:3]])

# Newton forward divided differences at nodes 0..N-1
diffs = ys[:]
newt = [diffs[0]]
for k in range(1, N):
    diffs = [diffs[i + 1] - diffs[i] for i in range(len(diffs) - 1)]
    newt.append(diffs[0])
deg = max(i for i, c in enumerate(newt) if c != 0)
print("degree of R(q):", deg, " nonzero newton coeffs:", sum(1 for c in newt if c != 0))

# Newton -> monomial basis
poly = [F(0)]
for k in range(deg + 1):
    term = [F(1)]
    for i in range(k):
        nxt = [F(0)] * (len(term) + 1)
        for j, c in enumerate(term):
            nxt[j + 1] += c
            nxt[j] -= c * i
        term = nxt
    if len(poly) < len(term):
        poly += [F(0)] * (len(term) - len(poly))
    for j, c in enumerate(term):
        poly[j] += newt[k] * c / factorial(k)
while poly and poly[-1] == 0:
    poly.pop()
print("monomial degree:", len(poly) - 1)

# verification at extra nodes
def newton_eval(t, coef):
    s = F(0)
    prod = F(1)
    for k, c in enumerate(coef):
        s += c * prod / factorial(k)
        prod *= (t - k)
    return s

bad = 0
for k in range(N, N + 7):
    direct = resultant_univ(as_u(P, F(k)), as_u(Qpoly, F(k)), DP, DQ)
    rec = newton_eval(F(k), newt)
    ok = direct == rec
    bad += not ok
    print(f"node {k}: match={ok} direct={str(direct)[:30]} rec={str(rec)[:30]}")
print("mismatches:", bad)

prim = frac_to_primitive(poly)
print("primitive degree:", len(prim) - 1)
print("coeff bit-length max:", max(x.bit_length() for x in prim))
print("first coeffs:", prim[:4])
print("last coeffs:", prim[-3:])

json.dump({"degree": len(prim) - 1, "coeffs_low_to_high": prim},
          open(os.path.join(HERE, "R_q.json"), "w"), indent=0)
print("saved R_q.json")
