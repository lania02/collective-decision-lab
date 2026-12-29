# -*- coding: utf-8 -*-
"""扩域 F_p[X]/(f) 算术与 L[V] 多项式运算（稠密表，升幂）。

元素：升幂系数列表，模 f 约化；f 为升幂列表（首项 mod p 非零）。
L[V] 多项式：列表 h，h[i] 为扩域元素（升幂列表）。
仅用于 R11 方向 3 的模 p 线性因子 / 次数判定；不做 QQ 重构。
"""
import modpoly as mpmod


class ExtF:
    def __init__(self, f, p):
        self.p = p
        self.f = mpmod.mmod(f, p)
        self.deg = len(self.f) - 1

    def reduce(self, a):
        return mpmod.mdivmod(a, self.f, self.p)[1]

    def one(self):
        return [1]

    def mul(self, a, b):
        return self.reduce(mpmod.mmul(a, b, self.p))

    def add(self, a, b):
        n = max(len(a), len(b))
        return mpmod.mmod(
            [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
             for i in range(n)], self.p)

    def sub(self, a, b):
        return mpmod.msub(a, b, self.p)

    def inv(self, a):
        a = self.reduce(a)
        if a == [0]:
            raise ZeroDivisionError("inv zero")
        p = self.p
        r0, r1 = self.f, a
        t0, t1 = [0], [1]
        while r1 != [0]:
            q, r2 = mpmod.mdivmod(r0, r1, p)
            r0, r1 = r1, r2
            t0, t1 = t1, mpmod.mmod(mpmod.msub(t0, mpmod.mmul(q, t1, p), p), p)
        inv_lc = pow(r0[-1], p - 2, p)
        return mpmod.mmod([x * inv_lc for x in t0], p)

    def pow(self, a, e):
        res = [1]
        base = self.reduce(a)
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def frob(self, a):
        return self.pow(a, self.p)


# ---------- L[V] 多项式 ----------

def _ltrip(h, ext):
    while len(h) > 1 and h[-1] == [0]:
        h.pop()
    return h


def padd(h1, h2, ext):
    n = max(len(h1), len(h2))
    out = [None] * n
    for i in range(n):
        a = h1[i] if i < len(h1) else [0]
        b = h2[i] if i < len(h2) else [0]
        out[i] = ext.add(a, b)
    return _ltrip(out, ext)


def psub(h1, h2, ext):
    n = max(len(h1), len(h2))
    out = [None] * n
    for i in range(n):
        a = h1[i] if i < len(h1) else [0]
        b = h2[i] if i < len(h2) else [0]
        out[i] = ext.sub(a, b)
    return _ltrip(out, ext)


def pmul(h1, h2, ext):
    if h1 == [[0]] or h2 == [[0]]:
        return [[0]]
    n = len(h1) + len(h2) - 1
    out = [[0] for _ in range(n)]
    for i, a in enumerate(h1):
        if a == [0]:
            continue
        for j, b in enumerate(h2):
            if b == [0]:
                continue
            out[i + j] = ext.add(out[i + j], ext.mul(a, b))
    return _ltrip(out, ext)


def pdivmod(h, g, ext):
    h = _ltrip([list(a) for a in h], ext)
    g = _ltrip([list(a) for a in g], ext)
    if g == [[0]]:
        raise ZeroDivisionError
    dg = len(g) - 1
    inv_lc = ext.inv(g[-1])
    q = [[0] for _ in range(max(1, len(h) - dg))]
    rem = h
    while len(rem) - 1 >= dg and rem != [[0]]:
        dr = len(rem) - 1
        c = ext.mul(rem[-1], inv_lc)
        q[dr - dg] = c
        for j in range(dg + 1):
            rem[dr - dg + j] = ext.sub(rem[dr - dg + j], ext.mul(c, g[j]))
        rem = _ltrip(rem, ext)
    return q, rem


def pgcd(h, g, ext):
    h, g = _ltrip([list(a) for a in h], ext), _ltrip([list(a) for a in g], ext)
    while g != [[0]]:
        _, r = pdivmod(h, g, ext)
        h, g = g, r
    if h == [[0]]:
        return [[0]]
    inv = ext.inv(h[-1])
    return [ext.mul(a, inv) for a in h]


def ppow(h, e, mod, ext):
    res = [[1]]
    base = pdivmod(h, mod, ext)[1]
    while e > 0:
        if e & 1:
            res = pdivmod(pmul(res, base, ext), mod, ext)[1]
        base = pdivmod(pmul(base, base, ext), mod, ext)[1]
        e >>= 1
    return res


def pfrob(h, mod, ext):
    """环 Frobenius：系数取 p 次幂，V -> V^p，模 mod 约化。"""
    vp = ppow([[0], [1]], ext.p, mod, ext)
    res = [[0]]
    cur = [[1]]
    for a in h:
        if a != [0]:
            term = pmul([ext.frob(a)], cur, ext)
            res = pdivmod(padd(res, term, ext), mod, ext)[1]
        cur = pdivmod(pmul(cur, vp, ext), mod, ext)[1]
    return pdivmod(res, mod, ext)[1]


def cz_split_L(h, ext, n_tries=40):
    """在 L 上拆分 h（h 在 L 上完全分裂为线性因子）。返回线性因子列表。"""
    from random import randrange
    p = ext.p
    e = (p - 1) // 2
    qsteps = ext.deg
    stack = [h]
    out = []
    while stack:
        hh = stack.pop()
        if pdeg(hh) <= 1:
            out.append(hh)
            continue
        split = False
        for _ in range(n_tries):
            alpha = [randrange(p)]
            beta = [randrange(p)]
            a = [beta, alpha]  # beta + alpha V
            ai = a
            prod = [[1]]
            for _i in range(qsteps):
                ai = pfrob(ai, hh, ext)
                prod = padd(prod, ppow(ai, e, hh, ext), ext) if False else pmul(
                    prod, ppow(ai, e, hh, ext), ext)
            prod = pdivmod(prod, hh, ext)[1]
            g1 = pgcd(hh, psub(prod, [ext.one()], ext), ext)
            if g1 != [[1]] and g1 != hh:
                qq, _ = pdivmod(hh, g1, ext)
                stack.extend([g1, qq])
                split = True
                break
        if not split:
            out.append(hh)
    return out


def pdeg(h):
    return len(h) - 1


def dda(k, ext, max_k=None):
    """在 L 上对 k 做 distinct-degree：返回 [(r, gcd(k, V^{q^r}-V) 次数)]。"""
    n = pdeg(k)
    if max_k is None:
        max_k = n
    qsteps = ext.deg  # |L| = p^deg
    cur = [[0], [1]]  # V
    vpoly = [[0], [1]]
    out = []
    for r in range(1, max_k + 1):
        for _ in range(qsteps):
            cur = pfrob(cur, k, ext)
        g = pgcd(k, psub(cur, vpoly, ext), ext)
        out.append((r, pdeg(g)))
    return out
