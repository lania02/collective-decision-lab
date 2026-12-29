# -*- coding: utf-8 -*-
"""R13：扫描素数 p，找 Pt 的一次根 β 使 f(β,V) 在 F_p 上 6 次不可约。
若存在，则 f(t*,V) 在 Q(t*) 上不可约（Gauss + 好约化），从而 deg(V*)=43*6=258。"""
import json, os, time, random
import resmod as R

HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
Pt_desc = D["Pt_desc"]
fV = D["coeffs_V_asc"]

def poly_eval(coeffs, x, p):
    r = 0
    for c in reversed(coeffs):
        r = (r * x + c) % p
    return r

def roots_mod(Pt_desc, p):
    f = R.trim([int(c) % p for c in reversed(Pt_desc)], p)
    if len(f) - 1 != 43:
        return None
    h = R.powmod([0, 1], p, f, p)
    g = R.gcd(R.sub(h, [0, 1], p), f, p)
    roots = []
    def split(poly):
        poly = R.trim(poly, p)
        d = len(poly) - 1
        if d <= 0:
            return
        if d == 1:
            roots.append((-poly[0] * pow(poly[1], p - 2, p)) % p)
            return
        while True:
            a = random.randrange(p)
            base = [a, 1]
            q = R.powmod(base, (p - 1) // 2, poly, p)
            hh = R.gcd(R.sub(q, [1], p), poly, p)
            if 1 <= len(hh) - 1 < d:
                split(hh)
                quo, _ = R.divmod_poly(poly, hh, p)
                split(quo)
                return
    split(g)
    # 简单根检查
    df = [i * f[i] % p for i in range(1, len(f))]
    out = []
    for r0 in set(roots):
        if poly_eval(f, r0, p) == 0 and poly_eval(df, r0, p) != 0:
            out.append(r0)
    return sorted(out)

def f_beta(beta, p):
    coeffs = []
    for j in range(len(fV)):
        c = 0
        xp = 1
        for k in range(len(fV[j])):
            c = (c + (fV[j][k] % p) * xp) % p
            xp = xp * beta % p
        coeffs.append(c)
    return R.trim(coeffs, p)

def primes_from(n):
    while True:
        isp = all(n % d for d in range(2, int(n**0.5) + 1))
        if isp:
            yield n
        n += 1

def scan(pmax=3000, limit_primes=400):
    hits = []
    tested = 0; with_root = 0; irred_tests = 0
    t0 = time.time()
    for p in primes_from(347):
        if tested >= limit_primes:
            break
        # 跳过坏素数：lc(Pt)、lc_V(f)、判别式因子等
        if int(Pt_desc[0]) % p == 0:
            continue
        # 为避免 f 的 V^6 系数被 p 整除
        lcV = [fV[6][k] % p for k in range(len(fV[6]))]
        if all(c == 0 for c in lcV):
            continue
        tested += 1
        roots = roots_mod(Pt_desc, p)
        if roots is None:
            continue
        if roots:
            with_root += 1
        for beta in roots:
            B = f_beta(beta, p)
            if len(B) - 1 != 6:
                continue
            irred_tests += 1
            if R.is_irreducible(B, p):
                rec = {"p": p, "beta": beta, "f_beta_asc": B,
                       "Pt_deriv_at_beta": poly_eval([i * int(c) % p for i, c in enumerate(reversed(Pt_desc))], beta, p),
                       "elapsed_s": round(time.time() - t0, 2),
                       "tested_primes": tested, "primes_with_root": with_root,
                       "irred_tests": irred_tests}
                hits.append(rec)
                print("HIT", rec, flush=True)
                return hits, {"tested": tested, "with_root": with_root, "irred_tests": irred_tests,
                              "elapsed_s": round(time.time() - t0, 2)}
    return hits, {"tested": tested, "with_root": with_root, "irred_tests": irred_tests,
                  "elapsed_s": round(time.time() - t0, 2)}

if __name__ == "__main__":
    hits, stat = scan(pmax=20000, limit_primes=300)
    print("STAT", stat)
    print("HITS", hits)
    json.dump({"hits": hits, "stat": stat}, open(os.path.join(HERE, "scan_hits.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)