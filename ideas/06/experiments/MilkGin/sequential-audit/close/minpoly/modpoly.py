# -*- coding: utf-8 -*-
"""Polynomial arithmetic over F_p, dense lists ascending powers."""
from random import randrange


def trim(a):
    a = a[:]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a


def mmod(a, p):
    return trim([x % p for x in a])


def madd(a, b, p):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return mmod(r, p)


def msub(a, b, p):
    n = max(len(a), len(b))
    r = [0] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] -= x
    return mmod(r, p)


def mmul(a, b, p):
    if not a or not b:
        return [0]
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            r[i + j] += x * y
    return mmod(r, p)


def mdivmod(a, b, p):
    a = trim(a[:]); b = trim(b[:])
    if b == [0]:
        raise ZeroDivisionError
    db = len(b) - 1
    inv_b = pow(b[-1], p - 2, p)
    q = [0] * max(1, len(a) - db)
    rem = a[:]
    while len(rem) - 1 >= db and rem != [0]:
        dr = len(rem) - 1
        coef = rem[-1] * inv_b % p
        q[dr - db] = coef
        for j in range(db + 1):
            rem[dr - db + j] = (rem[dr - db + j] - coef * b[j]) % p
        rem = trim(rem)
    return mmod(q, p), mmod(rem, p)


def mgcd(a, b, p):
    a, b = mmod(a, p), mmod(b, p)
    while b != [0]:
        _, rem = mdivmod(a, b, p)
        a, b = b, rem
    if a == [0]:
        return [0]
    inv = pow(a[-1], p - 2, p)
    return mmod([x * inv for x in a], p)


def mpow(a, e, p, modp=None):
    """a^e mod p, e nonnegative int; reduce modulo polynomial modp if given."""
    res = [1]
    base = mmod(a, p)
    if modp is not None:
        _, base = mdivmod(base, modp, p)
    while e > 0:
        if e & 1:
            res = mmul(res, base, p)
            if modp is not None:
                _, res = mdivmod(res, modp, p)
        base = mmul(base, base, p)
        if modp is not None:
            _, base = mdivmod(base, modp, p)
        e >>= 1
    return res


def mderiv(a, p):
    r = [0] * max(0, len(a) - 1)
    for i in range(1, len(a)):
        r[i - 1] = i * a[i] % p
    return mmod(r, p)


def fermat_inv(a, p):
    return pow(a % p, p - 2, p)


# ---------- factorization ----------

def squarefree_part(f, p):
    d = mderiv(f, p)
    g = mgcd(f, d, p)
    _, s = mdivmod(f, g, p)
    return s


def distinct_degree(f, p):
    """Return list of (k, product poly of degree-k irreducible factors)."""
    f = mmod(trim(f), p)
    out = []
    cur = [0, 1]  # x
    k = 1
    while len(f) - 1 > 0:
        cur = mpow(cur, p, p, f)  # x^{p^k} mod f
        g = mgcd(f, msub(cur, [0, 1], p), p)
        if g != [1]:
            out.append((k, g))
            f, _ = mdivmod(f, g, p)
        k += 1
        if k > len(f):
            break
    return out


def cz_split(f, p, degree, max_tries=60):
    """Split product of irreducible factors each of given degree; return list."""
    if len(f) - 1 == degree:
        return [mmod(f, p)]
    factors = []
    stack = [f]
    while stack:
        h = stack.pop()
        if len(h) - 1 == degree:
            factors.append(mmod(h, p))
            continue
        split = False
        for _ in range(max_tries):
            t = [randrange(p) for _ in range(1, min(len(h), p))]
            t = mmod(t, p)
            val = mpow(t, (p - 1) // 2, p, h)
            g = mgcd(h, msub(val, [1], p), p)
            if g != [1] and g != h:
                q, _ = mdivmod(h, g, p)
                stack.extend([g, q])
                split = True
                break
        if not split:
            factors.append(mmod(h, p))  # cannot split; keep whole
    uniq = []
    for fct in factors:
        if not any(mmod(fct, p) == u for u in uniq):
            uniq.append(fct)
    return uniq
