# -*- coding: utf-8 -*-
"""R12 探针 2b：调试轨道极小多项式与 f43 归属。"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf

p = 163
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
Kexpr = sp.sympify(open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1])
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

def poly_to_lv(Poly, ext):
    d = Poly.as_dict()
    lv = []
    for j in range(max(jj for (_, jj) in d) + 1):
        ci = {i: c for (i, jj), c in d.items() if jj == j}
        asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
        lv.append(ext.reduce(mpmod.mmod(asc, p)))
    return lv

Klv = poly_to_lv(sp.Poly(Kexpr, sp.symbols("t"), sp.symbols("V")), ext_t)
cur = [[0], [1]]
for _ in range(ext_t.deg):
    cur = vf.pfrob(cur, Klv, ext_t)
h1 = vf.pgcd(Klv, vf.psub(cur, [[0], [1]], ext_t), ext_t)
parts = vf.cz_split_L(h1, ext_t)
roots = []
for fct in parts:
    if len(fct) == 1: continue
    vi = ext_t.mul(ext_t.mul(fct[0], [p - 1]), ext_t.inv(fct[-1]))
    roots.append(vi)

def orbit_minpoly(v, ext):
    w = v
    poly = [[1]]
    for j in range(ext.deg):
        new = vf.pmul([[0], [1]], poly, ext)
        sub = vf.pmul([w], poly, ext)
        poly = vf.psub(new, sub, ext)
        w = ext.frob(w)
    return poly

for i, vi in enumerate(roots):
    g = orbit_minpoly(vi, ext_t)
    # 求值 g(vi)
    val = [1]
    for c in reversed(g):
        val = ext_t.mul(val, vi)
        val = ext_t.add(val, c)
    print(f"v{i+1} g(vi)={val} len={len(val)}", flush=True)
    gg = vf.pgcd(Klv, g, ext_t)
    print(f"  gcd(Klv,g) deg={vf.pdeg(gg)}", flush=True)
    # g 的 DDA（在 F_p 上）：把 g 系数抬到 F_p 列表
    gconst = [c[0] if len(c) == 1 else None for c in g]
    print(f"  g coeffs Fp? {all(x is not None for x in gconst)} lead={g[-1]}", flush=True)

desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
fT = mpmod.mmod(list(reversed(desc)), p)
sf = mpmod.squarefree_part(fT, p)
print(f"T deg={len(fT)-1} squarefree deg={len(sf)-1}", flush=True)
sdf = mpmod.distinct_degree(fT, p)
for k, gg in sdf:
    print(f"  group k={k} product={len(gg)-1}", flush=True)
f43 = [gg for k, gg in sdf if k == 43][0]
g43sf = mpmod.squarefree_part(f43, p)
print(f"f43 deg={len(f43)-1} sf deg={len(g43sf)-1}", flush=True)
parts43 = mpmod.cz_split(f43, p, 43, max_tries=300)
print("split:", [len(q)-1 for q in parts43], flush=True)

# g 与整 T 的 gcd
for i, vi in enumerate(roots):
    g = orbit_minpoly(vi, ext_t)
    gl = vf.pgcd(g, [[c] for c in fT], ext_t)
    print(f"gcd(orbit v{i+1}, T) deg={vf.pdeg(gl)}", flush=True)
