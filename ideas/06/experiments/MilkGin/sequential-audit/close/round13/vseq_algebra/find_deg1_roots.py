# -*- coding: utf-8 -*-
"""扫描 Pt 不可约素数，计算 f(t,V) 在 L_t 的线性根个数；只保留 deg=1 的唯一根。"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, os.path.join(EXP, "close", "round11", "vseq_algebra"))
sys.path.insert(0, os.path.join(EXP, "close", "minpoly"))
import modpoly as mpmod
import vfield as vf
import resmod as R

D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
fV = D["coeffs_V_asc"]; Pt_desc = D["Pt_desc"]
Pt_asc = [int(c) for c in reversed(Pt_desc)]
Pt_mod_all = Pt_asc

def is_prime(n):
    return n > 1 and all(n % d for d in range(2, int(n**0.5) + 1))

def h1_degree_and_root(p):
    t0 = time.time()
    ext = vf.ExtF([int(c) % p for c in Pt_asc], p)
    f_lv = [ext.reduce([int(c) % p for c in fV[j]]) for j in range(len(fV))]
    cur = [[0], [1]]
    for _ in range(ext.deg):
        cur = vf.pfrob(cur, f_lv, ext)
    h1 = vf.pgcd(f_lv, vf.psub(cur, [[0], [1]], ext), ext)
    deg = vf.pdeg(h1)
    root = None
    if deg == 1:
        # h1[0] + h1[1]*V = 0 -> V = -h1[0]/h1[1]
        root = ext.mul(ext.mul(h1[0], [p - 1]), ext.inv(h1[1]))
    return deg, root, round(time.time() - t0, 2)

if __name__ == "__main__":
    outpath = os.path.join(HERE, "lt_roots_deg1.json")
    data = json.load(open(outpath, encoding="utf-8")) if os.path.exists(outpath) else {"roots": {}}
    target = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    start = int(sys.argv[2]) if len(sys.argv) > 2 else 2647
    t0 = time.time(); p = start - 1; added = 0
    while added < target and time.time() - t0 < 260:
        p += 1
        if not is_prime(p): continue
        if int(Pt_desc[0]) % p == 0: continue
        if not R.is_irreducible([c % p for c in Pt_asc], p):
            continue
        deg, root, sec = h1_degree_and_root(p)
        print(f"p={p} irred deg_h1={deg} sec={sec}", flush=True)
        if deg == 1:
            vec = [int(c) for c in root]
            data["roots"][str(p)] = {"p": p, "root": vec, "sec": sec}
            json.dump(data, open(outpath, "w", encoding="utf-8"))
            print("SAVED", p, flush=True)
            added += 1
    print("done added", added, "elapsed", round(time.time() - t0, 1))