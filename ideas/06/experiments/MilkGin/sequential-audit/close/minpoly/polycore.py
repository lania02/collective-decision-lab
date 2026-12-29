# -*- coding: utf-8 -*-
"""Exact polynomial core for the static two-audit algebraic computation.

Bivariate polynomials are dicts {(i,j): Fraction}, i = power of u, j = power of q.
A = g(q)*F(u) + u^2*w(q), B = 5*(3g + u^2), L = A/B.
P = A_u B - A B_u, Q = A_q B - A B_q (stationarity numerators, L=A/B).
H(V) = V B - A.
All arithmetic over Q (Fraction), no floating point.
"""
from fractions import Fraction as F
from math import gcd

ONE = {(0, 0): F(1)}
U = {(1, 0): F(1)}
Q = {(0, 1): F(1)}


def pm(a, b):
    r = {}
    for (i1, j1), v1 in a.items():
        for (i2, j2), v2 in b.items():
            k = (i1 + i2, j1 + j2)
            r[k] = r.get(k, F(0)) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}


def pa(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, F(0)) + v
        if r[k] == 0:
            del r[k]
    return r


def ps(a, s):
    return {k: v * s for k, v in a.items()} if s != 0 else {}


def pd(a, var):
    r = {}
    for (i, j), v in a.items():
        if var == 0 and i > 0:
            r[(i - 1, j)] = v * i
        if var == 1 and j > 0:
            r[(i, j - 1)] = v * j
    return r


def build():
    g = pa(pa(pa(ONE, ps(Q, -4)), ps(pm(Q, Q), 5)), ps(pm(pm(Q, Q), Q), -2))
    Fu = pa(pa(ps(U, 4), ps(pm(U, U), -1)), ps(pm(pm(U, U), U), -2))  # 4u-u^2-2u^3
    w = pa(pa(ps(Q, 2), ps(pm(Q, Q), -5)), ps(pm(pm(Q, Q), Q), 2))
    A = pa(pm(g, Fu), pm(pm(U, U), w))
    B = ps(pa(ps(g, 3), pm(U, U)), 5)
    P = pa(pm(pd(A, 0), B), ps(pm(A, pd(B, 0)), -1))
    Qpoly = pa(pm(pd(A, 1), B), ps(pm(A, pd(B, 1)), -1))
    return A, B, P, Qpoly, g, Fu, w


def deg_u(f):
    return max(i for (i, j) in f) if f else -1


def deg_q(f):
    return max(j for (i, j) in f) if f else -1


def as_u(f, qval):
    """coeffs in u evaluated at rational qval: list c_0..c_d (Fraction)."""
    d = deg_u(f)
    out = [F(0)] * (d + 1)
    for (i, j), v in f.items():
        out[i] += v * qval ** j
    while out and out[-1] == 0:
        out.pop()
    return out


def as_q(f, uval):
    d = deg_q(f)
    out = [F(0)] * (d + 1)
    for (i, j), v in f.items():
        out[j] += v * uval ** i
    while out and out[-1] == 0:
        out.pop()
    return out


# ---------- univariate dense lists of Fraction ----------

def uadd(a, b):
    n = max(len(a), len(b))
    r = [F(0)] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return r


def umul(a, b):
    r = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def umon(x, k):
    r = [F(0)] * (k + 1)
    r[k] = x
    return r


def det_frac(M):
    n = len(M)
    M = [row[:] for row in M]
    s = F(1)
    for c in range(n):
        piv = None
        for r in range(c, n):
            if M[r][c] != 0:
                piv = r
                break
        if piv is None:
            return F(0)
        if piv != c:
            M[c], M[piv] = M[piv], M[c]
            s = -s
        for r in range(c + 1, n):
            fac = M[r][c] / M[c][c]
            if fac == 0:
                continue
            for k in range(c, n):
                M[r][k] -= fac * M[c][k]
    p = s
    for c in range(n):
        p *= M[c][c]
    return p


def resultant_univ(a, b, da=None, db=None):
    """Res_x(a, b), lists of Fraction ascending powers.
    Fixed nominal degrees da,db: matrix size da+db, entries zero-padded.
    """
    if da is None:
        da = len(a) - 1
    if db is None:
        db = len(b) - 1
    def get(x, i):
        return x[i] if i < len(x) else F(0)
    n = da + db
    M = [[F(0)] * n for _ in range(n)]
    for i in range(db):
        for k in range(da + 1):
            M[i][i + k] = get(a, da - k)
    for i in range(da):
        for k in range(db + 1):
            M[db + i][i + k] = get(b, db - k)
    return det_frac(M)


def frac_to_primitive(poly):
    """list Fraction -> (integer primitive list, sign-normalized, lead > 0)."""
    den = 1
    for c in poly:
        den = den * c.denominator // gcd(den, c.denominator)
    ints = [int(c * den) for c in poly]
    g = 0
    for x in ints:
        g = gcd(g, abs(x))
    if g > 0:
        ints = [x // g for x in ints]
    while len(ints) > 1 and ints[-1] == 0:
        ints.pop()
    if ints[-1] < 0:
        ints = [-x for x in ints]
    return ints
