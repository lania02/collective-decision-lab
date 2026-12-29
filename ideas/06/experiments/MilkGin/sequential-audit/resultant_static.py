# -*- coding: utf-8 -*-
"""Exact interpolation of Res_u(P,Q)(q): determines the algebraic degree of the stationary q*."""
from fractions import Fraction as F

def pm(a, b):
    r = {}
    for (i1,j1), v1 in a.items():
        for (i2,j2), v2 in b.items():
            k = (i1+i2, j1+j2); r[k] = r.get(k, F(0)) + v1*v2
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

def as_u(f, q):
    """list c_0..c_d (coeffs in u) evaluated at rational q."""
    d = max(i for (i,j) in f)
    out = [F(0)]*(d+1)
    for (i,j), v in f.items():
        out[i] += v * q**j
    return out

def det(M):
    n = len(M); M = [row[:] for row in M]; s = F(1)
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c] != 0: piv = r; break
        if piv is None: return F(0)
        if piv != c: M[c], M[piv] = M[piv], M[c]; s = -s
        for r in range(c+1, n):
            fac = M[r][c]/M[c][c]
            for k in range(c, n): M[r][k] -= fac*M[c][k]
    p = s
    for c in range(n): p *= M[c][c]
    return p

def resultant(q):
    a = as_u(Ppoly, q); b = as_u(Qpoly, q)
    while len(a) > 0 and a[-1] == 0: a.pop()
    while len(b) > 0 and b[-1] == 0: b.pop()
    da, db = len(a)-1, len(b)-1
    n = da + db
    M = [[F(0)]*n for _ in range(n)]
    for i in range(db):
        for k in range(da+1): M[i][i+k] = a[da-k]
    for i in range(da):
        for k in range(db+1): M[db+i][i+k] = b[db-k]
    return det(M)

# sample and Newton interpolate at q = 0,1,2,...
N = 60
ys = [resultant(F(k)) for k in range(N)]
print("samples", [float(y) if abs(y) < 1e300 else 'big' for y in ys[:3]])
# Newton forward differences
diffs = ys[:]
newt = [diffs[0]]
for k in range(1, N):
    diffs = [diffs[i+1]-diffs[i] for i in range(len(diffs)-1)]
    newt.append(diffs[0])
# leading nonzero difference -> degree
deg = max(i for i,c in enumerate(newt) if c != 0)
print("degree of resultant polynomial:", deg)
print("newton coeffs nonzero:", sum(1 for c in newt if c != 0))
# leading coefficient in monomial basis: newt[deg] / deg!  -> convert
from math import factorial
print("leading coeff =", newt[deg]/factorial(deg))
# polynomial evaluation root check near q*
qstar = F(17056901467, 10**12)
val = sum(newt[k]* (qstar*(qstar-1)*(qstar-2)) if False else 0 for k in range(0))
# proper newton eval
def newton_eval(t, coef):
    s = F(0); prod = F(1)
    for k, c in enumerate(coef):
        s += c*prod; prod *= (t - k)
    return s
print("R(q*) ≈", float(newton_eval(qstar, newt)))
# coefficients in monomial basis
poly = [F(0)]
for k in range(deg+1):
    # add newt[k] * prod_{i<k}(q-i)
    term = [F(1)]
    for i in range(k):
        new = [F(0)]*(len(term)+1)
        for j, c in enumerate(term):
            new[j+1] += c; new[j] -= c*i
        term = new
    if len(poly) < len(term): poly += [F(0)]*(len(term)-len(poly))
    for j, c in enumerate(term): poly[j] += newt[k]*c
while poly and poly[-1]==0: poly.pop()
print("polynomial degree:", len(poly)-1)
print("num nonzero coeffs:", sum(1 for c in poly if c != 0))
print("first coeffs:", [str(c) for c in poly[:5]])
print("last coeffs:", [str(c) for c in poly[-3:]])