# -*- coding: utf-8 -*-
"""R14：在 (Z/p^N Z)[t]/(Pt) 提升 R1p(t,s) 的 L_t 线性根，有理重构 S(t)。
p=421, root from s_roots_421.json. 之后用 verify_S.py 精确检验 R1p(t,S(t))≡0 mod Pt。
"""
import os, json, math, time

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
Pt_desc = [int(c) for c in D["Pt_desc"]]
Pt_asc = list(reversed(Pt_desc))
Ndeg = len(Pt_asc) - 1  # 43

R1j = json.load(open(os.path.join(HERE, "R1p.json"), encoding="utf-8"))
deg_t = R1j["deg_t"]; deg_s = R1j["deg_s"]
# coeffs_s_asc[j] = list of integer coeffs asc in t
coeffs_s_asc = [[0] * (deg_t + 1) for _ in range(deg_s + 1)]
for key, v in R1j["coeffs"].items():
    i, j = map(int, key.split(','))
    coeffs_s_asc[j][i] = int(v)


def mul_mod(a, b, MOD, pt_monic):
    c = [0] * (2 * Ndeg - 1)
    for i, ai in enumerate(a):
        if ai:
            for j, bj in enumerate(b):
                if bj:
                    c[i + j] += ai * bj
    for k in range(len(c) - 1, Ndeg - 1, -1):
        coef = c[k] % MOD
        if coef:
            base = k - Ndeg
            for j in range(Ndeg):
                c[base + j] -= coef * pt_monic[j]
            c[k] = 0
    return [c[i] % MOD for i in range(Ndeg)]


def add_mod(a, b, MOD):
    return [(x + y) % MOD for x, y in zip(a, b)]


def sub_mod(a, b, MOD):
    return [(x - y) % MOD for x, y in zip(a, b)]


def poly_t_to_ring(coeffs, MOD, pt_monic):
    c = [int(x) % MOD for x in coeffs]
    if len(c) <= Ndeg:
        return c + [0] * (Ndeg - len(c))
    for k in range(len(c) - 1, Ndeg - 1, -1):
        coef = c[k] % MOD
        if coef:
            base = k - Ndeg
            for j in range(Ndeg):
                c[base + j] -= coef * pt_monic[j]
    return [c[i] % MOD for i in range(Ndeg)]


def make_pt_monic(MOD):
    inv = pow(Pt_asc[-1], -1, MOD)
    return [(x * inv) % MOD for x in Pt_asc]


def eval_poly(v, F_list, MOD, ptm):
    res = [0] * Ndeg
    for F in reversed(F_list):
        res = mul_mod(res, v, MOD, ptm)
        res = add_mod(res, F, MOD)
    return res


def invert_ring(a, p, pt_monic_modp):
    import sympy as sp
    t = sp.symbols("t")
    ap = sp.Poly([x % p for x in reversed(a)], t, modulus=p)
    pp = sp.Poly([x % p for x in reversed(pt_monic_modp)], t, modulus=p)
    inv = ap.invert(pp)
    cs = [int(c) % p for c in reversed(inv.all_coeffs())]
    return cs + [0] * (Ndeg - len(cs))


def lift_inverse(a, MOD, p, ptm):
    m = p
    inv = invert_ring([x % p for x in a], p, [x % p for x in ptm])
    while m < MOD:
        m2 = min(m * m, MOD)
        pt2 = [x % m2 for x in ptm]
        am = [x % m2 for x in a]
        ainv = mul_mod(am, inv, m2, pt2)
        two_minus = sub_mod([2] + [0] * (Ndeg - 1), ainv, m2)
        inv = mul_mod(inv, two_minus, m2, pt2)
        m = m2
    return inv


def ratrec(c, M):
    c %= M
    r0, r1 = M, c
    s0, s1 = 0, 1
    while r1 and r1 * r1 >= M // 2:
        q = r0 // r1
        r0, r1 = r1, r0 - q * r1
        s0, s1 = s1, s0 - q * s1
    if not r1 or s1 * s1 >= M // 2 or math.gcd(r1, s1) != 1:
        return None
    num, den = r1, s1
    if den < 0: num, den = -num, -den
    if (num - den * c) % M != 0:
        return None
    return (num, den)


if __name__ == "__main__":
    p = 421
    rootsj = json.load(open(os.path.join(HERE, "s_roots_421.json"), encoding="utf-8"))
    s0 = rootsj["roots"][0]
    s0 = s0 + [0] * (Ndeg - len(s0))
    digits = 2400
    K = int(math.ceil(digits / math.log10(p)))
    MOD = p
    ptm = make_pt_monic(MOD)
    def prep(MOD):
        ptm = make_pt_monic(MOD)
        Fs = [poly_t_to_ring(coeffs_s_asc[j], MOD, ptm) for j in range(len(coeffs_s_asc))]
        dFs = [poly_t_to_ring([j * coeffs_s_asc[j][i] for i in range(deg_t + 1)], MOD, ptm)
               for j in range(1, len(coeffs_s_asc))]
        return Fs, dFs, ptm
    Fs, dFs, ptm = prep(MOD)
    s = [x % p for x in s0]
    assert all(x == 0 for x in eval_poly(s, Fs, MOD, ptm)), "initial root check failed"
    t0 = time.time()
    while MOD < p ** K:
        MOD2 = min(MOD * MOD, p ** K)
        Fs2, dFs2, ptm2 = prep(MOD2)
        s2 = [x % MOD2 for x in s]
        fv = eval_poly(s2, Fs2, MOD2, ptm2)
        dfv = eval_poly(s2, dFs2, MOD2, ptm2)
        inv = lift_inverse(dfv, MOD2, p, ptm2)
        delta = mul_mod(fv, inv, MOD2, ptm2)
        s = sub_mod(s2, delta, MOD2)
        chk = eval_poly(s, Fs2, MOD2, ptm2)
        print(f"MOD bits {MOD2.bit_length()} check_zero={all(x==0 for x in chk)} time={time.time()-t0:.1f}s", flush=True)
        MOD = MOD2
    S = [ratrec(x, MOD) for x in s]
    print("rec all", all(r is not None for r in S))
    if all(r is not None for r in S):
        print("max num", max(abs(a) for a, b in S), "max den", max(b for a, b in S))
        json.dump({"p": p, "digits": digits, "MOD": MOD, "S": [[a, b] for a, b in S]},
                  open(os.path.join(HERE, "S_hensel.json"), "w", encoding="utf-8"))
        print("wrote S_hensel.json")