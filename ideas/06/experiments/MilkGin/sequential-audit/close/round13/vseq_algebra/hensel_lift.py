# -*- coding: utf-8 -*-
"""在 L_t 的 p-adic 提升环 (Z/p^N Z)[t]/(Pt) 中对 f(t,V) 的线性根做 Hensel 提升，
再对 43 个系数逐项做有理重构，得到候选 R(t) ∈ Q[t] (deg<43)。"""
import os, json, math, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
fV = D["coeffs_V_asc"]
Pt_desc = [int(c) for c in D["Pt_desc"]]
Pt_asc = list(reversed(Pt_desc))
Ndeg = len(Pt_asc) - 1  # 43

def trim_ring(a, MOD):
    a = [x % MOD for x in a]
    return a[:Ndeg] + [0] * max(0, Ndeg - len(a))

def mul_mod(a, b, MOD, pt_monic):
    # a,b length Ndeg; pt_monic length Ndeg+1 monic asc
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

def scalar_mul(a, s, MOD):
    return [x * s % MOD for x in a]

def poly_t_to_ring(coeffs, MOD):
    # integer coeffs asc in t; reduce modulo Pt (monic) mod MOD
    c = [int(x) % MOD for x in coeffs]
    if len(c) <= Ndeg:
        return c + [0] * (Ndeg - len(c))
    # Pt over MOD monic
    for k in range(len(c) - 1, Ndeg - 1, -1):
        coef = c[k] % MOD
        if coef:
            base = k - Ndeg
            for j in range(Ndeg):
                c[base + j] -= coef * pt_monic[j]
    return [c[i] % MOD for i in range(Ndeg)]

# Pt monic preparation per MOD
def make_pt_monic(MOD, p):
    lead = Pt_asc[-1] % MOD
    inv = pow(Pt_asc[-1], -1, MOD)
    return [(x * inv) % MOD for x in Pt_asc]

def eval_f(v, F_list, MOD, pt_monic):
    res = [0] * Ndeg
    for F in reversed(F_list):
        res = mul_mod(res, v, MOD, pt_monic)
        res = add_mod(res, F, MOD)
    return res

def eval_dV(v, dF_list, MOD, pt_monic):
    res = [0] * Ndeg
    for F in reversed(dF_list):
        res = mul_mod(res, v, MOD, pt_monic)
        res = add_mod(res, F, MOD)
    return res

def invert_ring(a, MOD, p, pt_monic):
    # a unit mod p; first inverse mod p via sympy
    if MOD == p:
        t = sp.symbols("t")
        ap = sp.Poly([x % p for x in reversed(a)], t, modulus=p)
        # pt_monic mod p
        pp = sp.Poly([x % p for x in reversed(pt_monic)], t, modulus=p)
        inv = ap.invert(pp)
        coeffs = [int(c) % p for c in reversed(inv.all_coeffs())]
        return coeffs + [0] * (Ndeg - len(coeffs))
    raise ValueError

def lift_inverse(a, MOD, p, pt_monic):
    # Newton from mod p to MOD (MOD = p^N)
    m = p
    inv = invert_ring([x % p for x in a], p, p, [x % p for x in pt_monic])
    while m < MOD:
        m2 = min(m * m, MOD)
        # need pt_monic mod m2, but pass full mod MOD; mul_mod handles pt_monic mod m2
        # ensure pt_monic entries reduced not necessary; use mod m2 inside
        ptm = [x % m2 for x in pt_monic]
        am = [x % m2 for x in a]
        # inv = inv * (2 - a*inv) mod m2
        ainv = mul_mod(am, inv, m2, ptm)
        two_minus = sub_mod([2] + [0] * (Ndeg - 1), ainv, m2)
        inv = mul_mod(inv, two_minus, m2, ptm)
        m = m2
    return inv

if __name__ == "__main__":
    p = 421
    L = json.load(open(os.path.join(HERE, "lt_roots_421.json"), encoding="utf-8"))
    v0 = L["roots"][0]
    v0 = v0 + [0] * (Ndeg - len(v0))
    # target p^K with K digits enough: 50 digits
    K = int(math.ceil(2400 / math.log10(p)))
    # start precision m=p
    MOD = p
    pt_monic = make_pt_monic(MOD, p)
    # F_list polynomial coeffs in t converted each precision; do reduction mod Pt mod MOD
    def prep_F(MOD):
        ptm = make_pt_monic(MOD, p)
        Fs = [poly_t_to_ring(row, MOD) for row in fV]
        dFs = [poly_t_to_ring([j * fV[j][k] for k in range(len(fV[j]))], MOD)
               for j in range(1, len(fV))]
        return Fs, dFs, ptm
    Fs, dFs, ptm = prep_F(MOD)
    v = [x % p for x in v0]
    assert all(x == 0 for x in eval_f(v, Fs, MOD, ptm)), "initial root check failed"
    t0 = time.time()
    while MOD < p ** K:
        MOD2 = min(MOD * MOD, p ** K)
        Fs2, dFs2, ptm2 = prep_F(MOD2)
        v2 = [x % MOD2 for x in v]
        fv = eval_f(v2, Fs2, MOD2, ptm2)
        dfv = eval_dV(v2, dFs2, MOD2, ptm2)
        inv = lift_inverse(dfv, MOD2, p, ptm2)
        # Wait lift_inverse needs a mod MOD2; adjust below
        # compute delta = f * inv
        delta = mul_mod(fv, inv, MOD2, ptm2)
        v = sub_mod(v2, delta, MOD2)
        # verify
        chk = eval_f(v, Fs2, MOD2, ptm2)
        print(f"MOD bits {MOD2.bit_length()} check_zero={all(x==0 for x in chk)} time={time.time()-t0:.1f}s", flush=True)
        MOD = MOD2
    # Now MOD = p^K; rational reconstruction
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
    R = [ratrec(x, MOD) for x in v]
    print("rec all", all(r is not None for r in R))
    if all(r is not None for r in R):
        print("max num", max(abs(a) for a, b in R), "max den", max(b for a, b in R))
        json.dump({"p": p, "digits": K, "MOD": MOD, "R": [[a, b] for a, b in R]},
                  open(os.path.join(HERE, "R_hensel.json"), "w", encoding="utf-8"))
        print("wrote R_hensel.json")