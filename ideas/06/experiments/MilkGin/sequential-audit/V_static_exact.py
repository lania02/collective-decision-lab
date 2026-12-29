import os as _os
_ROOT = _os.path.dirname(_os.path.abspath(__file__))  # experiment root of this file
# -*- coding: utf-8 -*-
"""High-precision V_static via Decimal Newton on the bivariate polynomial system."""
from decimal import Decimal, getcontext
from fractions import Fraction as F

getcontext().prec = 400

def pm(a, b):
    r = {}
    for (i1,j1), v1 in a.items():
        for (i2,j2), v2 in b.items():
            k = (i1+i2, j1+j2)
            r[k] = r.get(k, F(0)) + v1*v2
    return {k:v for k,v in r.items() if v != 0}
def pa(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, F(0)) + v
        if r[k] == 0: del r[k]
    return r
def ps(a, s): return {k: v*s for k, v in a.items()} if s != 0 else {}
def pd(a, var):
    r = {}
    for (i,j), v in a.items():
        if var == 0 and i > 0: r[(i-1, j)] = v*i
        if var == 1 and j > 0: r[(i, j-1)] = v*j
    return r

ONE = {(0,0): F(1)}; U = {(1,0): F(1)}; Q = {(0,1): F(1)}
g = pa(pa(pa(ONE, ps(Q, -4)), ps(pm(Q,Q), 5)), ps(pm(pm(Q,Q),Q), -2))
f4 = pa(pa(ps(U, 4), ps(pm(U,U), -1)), ps(pm(pm(U,U),U), -2))
w = pa(pa(ps(Q, 2), ps(pm(Q,Q), -5)), ps(pm(pm(Q,Q),Q), 2))
A = pa(pm(g, f4), pm(pm(U,U), w))
B = ps(pa(ps(g, 3), pm(U,U)), 5)
Ppoly = pa(pm(pd(A,0), B), ps(pm(A, pd(B,0)), -1))
Qpoly = pa(pm(pd(A,1), B), ps(pm(A, pd(B,1)), -1))
Ppu, Ppq = pd(Ppoly,0), pd(Ppoly,1)
Qpu, Qpq = pd(Qpoly,0), pd(Qpoly,1)

def dec(fr): return Decimal(fr.numerator)/Decimal(fr.denominator)

def ev(poly, u, q):
    s = Decimal(0)
    for (i,j), v in poly.items():
        s += dec(v) * (u**i) * (q**j)
    return s

u = Decimal('0.6065168453193286'); q = Decimal('0.017056908703804496')
for it in range(40):
    Pp, Pq = ev(Ppoly,u,q), ev(Qpoly,u,q)
    a11,a12,a21,a22 = ev(Ppu,u,q), ev(Ppq,u,q), ev(Qpu,u,q), ev(Qpq,u,q)
    det = a11*a22 - a12*a21
    du = (a22*Pp - a12*Pq)/det
    dq = (-a21*Pp + a11*Pq)/det
    u, q = u - du, q - dq
    if abs(du) + abs(dq) < Decimal('1e-380'):
        break
V = ev(A,u,q)/ev(B,u,q)
print("iters", it)
print("u =", str(u)[:100])
print("q =", str(q)[:100])
print("V =", str(V)[:100])
print("V30:", str(V)[:32])
# save as strings
open(_os.path.join(_ROOT, "hp_values.txt"),"w").write(f"{u}\n{q}\n{V}\n")

