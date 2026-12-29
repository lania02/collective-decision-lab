# -*- coding: utf-8 -*-
"""模 p 多项式工具 + 结式（求值-插值）+ DDF/不可约测试。"""
import random

def trim(a, p):
    a = [x % p for x in a]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    return a if a else [0]

def add(a, b, p):
    n = max(len(a), len(b)); c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p
    return trim(c, p)

def sub(a, b, p):
    n = max(len(a), len(b)); c = [0] * n
    for i in range(n):
        c[i] = ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p
    return trim(c, p)

def mul(a, b, p):
    if len(a) == 1 and a[0] == 0 or len(b) == 1 and b[0] == 0:
        return [0]
    c = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] = (c[i + j] + ai * bj) % p
    return trim(c, p)

def divmod_poly(a, b, p):
    a = trim(list(a), p); b = trim(list(b), p)
    if len(b) == 1 and b[0] == 0:
        raise ZeroDivisionError
    if len(a) < len(b):
        return [0], a
    inv = pow(b[-1], p - 2, p)
    q = [0] * (len(a) - len(b) + 1)
    r = a[:]
    db = len(b) - 1
    while len(r) - 1 >= db and not (len(r) == 1 and r[0] == 0):
        d = len(r) - 1 - db
        coef = r[-1] * inv % p
        q[d] = coef
        if coef:
            for j in range(db + 1):
                r[d + j] = (r[d + j] - coef * b[j]) % p
        while len(r) > 1 and r[-1] == 0:
            r.pop()
    return trim(q, p), trim(r, p)

def mod_poly(a, m, p):
    return divmod_poly(a, m, p)[1]

def powmod(base, e, m, p):
    res = [1]; b = mod_poly(base, m, p)
    while e:
        if e & 1:
            res = mod_poly(mul(res, b, p), m, p)
        e >>= 1
        if e:
            b = mod_poly(mul(b, b, p), m, p)
    return res

def gcd(a, b, p):
    a = trim(list(a), p); b = trim(list(b), p)
    while not (len(b) == 1 and b[0] == 0):
        a, b = b, mod_poly(a, b, p)
    inv = pow(a[-1], p - 2, p)
    return trim([c * inv % p for c in a], p)

def resultant(A, B, p):
    """Res_t(A,B) mod p，输入升幂，返回域元素。"""
    A = trim(list(A), p); B = trim(list(B), p)
    if (len(A) == 1 and A[0] == 0) or (len(B) == 1 and B[0] == 0):
        return 0
    acc = 1
    while len(B) > 1:
        m = len(A) - 1; n = len(B) - 1
        if m == 0:
            return 0
        _, R = divmod_poly(A, B, p)
        if len(R) == 1 and R[0] == 0:
            return 0
        r = len(R) - 1
        if (m * n) & 1:
            acc = (-acc) % p
        acc = acc * pow(B[-1], m - r, p) % p
        A, B = B, R
    # B 为常数
    return acc * pow(B[0], len(A) - 1, p) % p

def interpolate_consecutive(ys, p):
    """给定 f(0),...,f(D)，返回升幂系数。"""
    D = len(ys) - 1
    # 前向差分首项
    diff = [y % p for y in ys]
    newton = []
    for k in range(D + 1):
        newton.append(diff[0])
        diff = [(diff[i + 1] - diff[i]) % p for i in range(len(diff) - 1)]
    # 除以 k! 得 Newton 系数
    fact = 1
    for k in range(D + 1):
        if k > 0:
            fact = fact * k % p
        newton[k] = newton[k] * pow(fact, p - 2, p) % p
    # 转单项式：累加 newton[k] * x(x-1)...(x-k+1)
    res = [0] * (D + 1)
    basis = [1]
    for k in range(D + 1):
        nk = newton[k]
        if nk:
            for i, c in enumerate(basis):
                res[i] = (res[i] + nk * c) % p
        if k < D:
            # basis *= (x - k)
            nb = [0] * (len(basis) + 1)
            for i, c in enumerate(basis):
                nb[i] = (nb[i] - k * c) % p
                nb[i + 1] = (nb[i + 1] + c) % p
            basis = nb
    return trim(res, p)

def eval_poly(coeffs, x, p):
    r = 0
    for c in reversed(coeffs):
        r = (r * x + c) % p
    return r

def ddf(poly, p):
    """不同次数分解，返回 [(d, deg)] 列表（不展开因子）。"""
    f = trim(list(poly), p)
    inv_lc = pow(f[-1], p - 2, p)
    f = [c * inv_lc % p for c in f]
    out = []
    h = [0, 1]  # x
    d = 1
    n = len(f) - 1
    while n >= 2 * d:
        h = powmod(h, p, f, p)
        g = gcd(sub(h, [0, 1], p), f, p)
        if len(g) > 1:
            out.append((d, len(g) - 1))
            f, _ = divmod_poly(f, g, p)
            h = mod_poly(h, f, p)
            n = len(f) - 1
        d += 1
    if len(f) > 1:
        out.append((n, n))
    return out

def is_irreducible(f, p):
    n = len(f) - 1
    if n <= 0:
        return False
    # 无平方 + 不可约判据
    x = [0, 1]
    # gcd(x^{p^{n/q}} - x, f) = 1 for prime q | n
    # 以及 x^{p^n} = x
    # 逐步做 Frobenius 并缓存
    h = [0, 1]
    cache = {1: h}
    def frob_pow(exp):
        # 返回 x^{p^exp}
        cur = [0, 1]
        for _ in range(exp):
            cur = powmod(cur, p, f, p)
        return cur
    # 先检查平方自由：gcd(f,f')=1
    df = [(i * f[i]) % p for i in range(1, len(f))]
    if len(gcd(f, df, p)) > 1:
        return False
    # 试除 n 的素因子
    nn = n; primes = []
    q = 2
    while q * q <= nn:
        if nn % q == 0:
            primes.append(q)
            while nn % q == 0:
                nn //= q
        q += 1
    if nn > 1:
        primes.append(nn)
    for q in primes:
        g = gcd(sub(frob_pow(n // q), [0, 1], p), f, p)
        if len(g) > 1:
            return False
    return sub(frob_pow(n), [0, 1], p) == [0]

def resultant_biv_mod(Pt_desc, f_coeffs_V_asc, p):
    """返回 Res_t(Pt, f(t,V)) 关于 V 的升幂系数，mod p。
    Pt_desc 降幂；f_coeffs_V_asc[j][k] 为 V^j t^k 系数（升幂 t）。"""
    Pt = [int(c) % p for c in reversed(Pt_desc)]
    Pt = trim(Pt, p)
    dV = len(f_coeffs_V_asc) - 1
    dPt = len(Pt) - 1
    D = dPt * dV
    max_k = max(len(row) for row in f_coeffs_V_asc)
    vals = []
    for x in range(D + 1):
        # f(t,x) 的升幂系数
        B = [0] * max_k
        xp = 1
        for j in range(dV + 1):
            cj = f_coeffs_V_asc[j]
            for k in range(len(cj)):
                B[k] = (B[k] + xp * (cj[k] % p)) % p
            xp = xp * x % p
        vals.append(resultant(Pt, trim(B, p), p))
    R = interpolate_consecutive(vals, p)
    return R, D

def test_resultant():
    # 用 sympy 随机小例验证 resulting 函数
    import sympy as sp
    for p in (101, 163, 1009):
        for _ in range(5):
            m = random.randint(1, 5); n = random.randint(1, 4)
            A = [random.randrange(p) for _ in range(m + 1)]
            B = [random.randrange(p) for _ in range(n + 1)]
            if A[-1] == 0: A[-1] = 1
            if B[-1] == 0: B[-1] = 1
            t = sp.symbols("t")
            Ae = sum(sp.Integer(c) * t**i for i, c in enumerate(A))
            Be = sum(sp.Integer(c) * t**i for i, c in enumerate(B))
            Re = int(sp.resultant(Ae, Be)) % p
            R = resultant(A, B, p)
            assert Re == R or Re == (-R) % p, (p, A, B, Re, R)
    print("resultant tests OK")

if __name__ == "__main__":
    test_resultant()
    import json, os, time
    here = os.path.dirname(os.path.abspath(__file__))
    d = json.load(open(os.path.join(here, "f_biv.json"), encoding="utf-8"))
    t0 = time.time()
    p = 1009
    R, D = resultant_biv_mod(d["Pt_desc"], d["coeffs_V_asc"], p)
    print(f"p={p} deg R =", len(R) - 1, "D =", D, "time", round(time.time() - t0, 2))
    print("DDF =", ddf(R, p), "time", round(time.time() - t0, 2))