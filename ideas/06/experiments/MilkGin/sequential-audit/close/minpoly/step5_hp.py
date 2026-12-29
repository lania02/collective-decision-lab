# -*- coding: utf-8 -*-
"""High-precision stationary point via Decimal Newton on P=Q=0; save u,q,V."""
import os
from decimal import Decimal, getcontext
from fractions import Fraction as F
from polycore import build, pd as pderiv

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()
Ppu, Ppq = pderiv(P, 0), pderiv(P, 1)
Qpu, Qpq = pderiv(Qpoly, 0), pderiv(Qpoly, 1)

PREC = 1500
getcontext().prec = PREC


def dec(fr):
    return Decimal(fr.numerator) / Decimal(fr.denominator)


def ev(poly, u, q):
    s = Decimal(0)
    for (i, j), v in poly.items():
        s += dec(v) * (u ** i) * (q ** j)
    return s


u = Decimal('0.606516839154168549099347722968748327')
q = Decimal('0.017056901467067884967706735509032127966')
for it in range(60):
    Pp, Pq = ev(P, u, q), ev(Qpoly, u, q)
    a11, a12 = ev(Ppu, u, q), ev(Ppq, u, q)
    a21, a22 = ev(Qpu, u, q), ev(Qpq, u, q)
    det = a11 * a22 - a12 * a21
    du = (a22 * Pp - a12 * Pq) / det
    dq = (-a21 * Pp + a11 * Pq) / det
    u, q = u - du, q - dq
    if abs(du) + abs(dq) < Decimal(10) ** (-(PREC - 30)):
        break

V = ev(A, u, q) / ev(B, u, q)
print("iters", it, "prec", PREC)
print("u", str(u)[:60])
print("q", str(q)[:60])
print("V", str(V)[:60])
open(os.path.join(HERE, "hp1500.txt"), "w").write(f"{u}\n{q}\n{V}\n")
