# -*- coding: utf-8 -*-
"""极小多项式（单项式字典）运算库；支持 float / Fraction。"""

def add(*ps):
    r = {}
    for p in ps:
        for k, v in p.items():
            r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}

def scale(s, p):
    return {k: s * v for k, v in p.items() if s * v != 0}

def mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2])
            r[k] = r.get(k, 0) + v1 * v2
    return {k: v for k, v in r.items() if v != 0}

def monomial_power(var, exp):
    e = [0, 0, 0]; e[var] = exp
    return {tuple(e): 1}

def eval_poly(p, r):
    return sum(v * r[0]**k[0] * r[1]**k[1] * r[2]**k[2] for k, v in p.items())

def enclose(p, L, U):
    """多项式在盒 [L,U] 上的区间包裹 (lo,hi)；单项式指数非负。"""
    lo = hi = None
    for k, v in p.items():
        m_lo = L[0]**k[0] * L[1]**k[1] * L[2]**k[2]
        m_hi = U[0]**k[0] * U[1]**k[1] * U[2]**k[2]
        if v >= 0:
            t_lo, t_hi = v * m_lo, v * m_hi
        else:
            t_lo, t_hi = v * m_hi, v * m_lo
        lo = t_lo if lo is None else lo + t_lo
        hi = t_hi if hi is None else hi + t_hi
    return lo, hi
