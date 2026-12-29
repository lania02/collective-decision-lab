# -*- coding: utf-8 -*-
"""提取 L_t=F_p[t]/(Pt) 上 f(t,V) 的线性根系数向量（模 p）。"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
R11 = os.path.join(EXP, "close", "round11", "vseq_algebra")
MIN = os.path.join(EXP, "close", "minpoly")
sys.path.insert(0, R11); sys.path.insert(0, MIN)
import modpoly as mpmod
import vfield as vf

D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
fV = D["coeffs_V_asc"]
Pt_desc = D["Pt_desc"]

def roots_at_prime(p, verbose=True):
    t0 = time.time()
    ext = vf.ExtF([int(c) % p for c in reversed(Pt_desc)], p)
    # f as list of V coefficients, each an ext element (poly in t ascending)
    f_lv = []
    for j in range(len(fV)):
        coeff = [int(c) % p for c in fV[j]]
        f_lv.append(ext.reduce(coeff))
    cur = [[0], [1]]
    for _ in range(ext.deg):
        cur = vf.pfrob(cur, f_lv, ext)
    h1 = vf.pgcd(f_lv, vf.psub(cur, [[0], [1]], ext), ext)
    if verbose:
        print(f"p={p} h1 deg={vf.pdeg(h1)} time={time.time()-t0:.1f}s", flush=True)
    parts = vf.cz_split_L(h1, ext)
    roots = []
    for fct in parts:
        if len(fct) == 1:
            continue
        a, b = fct[-1], fct[0]
        roots.append(ext.mul(ext.mul(b, [p - 1]), ext.inv(a)))
    return p, roots, round(time.time() - t0, 2)

if __name__ == "__main__":
    p = int(sys.argv[1]) if len(sys.argv) > 1 else 163
    p, roots, sec = roots_at_prime(p)
    print("roots", len(roots), "sec", sec)
    out = {"p": p, "sec": sec, "roots": []}
    for r in roots:
        # r is reduced polynomial in t ascending length<=43
        vec = [int(c) for c in r]
        out["roots"].append(vec)
        print("len", len(vec), vec[:8])
    json.dump(out, open(os.path.join(HERE, f"lt_roots_{p}.json"), "w", encoding="utf-8"))
    print("wrote", f"lt_roots_{p}.json")