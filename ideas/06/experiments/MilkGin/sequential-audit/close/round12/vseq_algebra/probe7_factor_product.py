# -*- coding: utf-8 -*-
"""R12 探针 7：核验两支轨道极小多项式 g1·g2 = f43（43 组乘积 86）。"""
import os, sys, json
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
    d = Poly.as_dict(); lv = []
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
    roots.append(ext_t.mul(ext_t.mul(fct[0], [p - 1]), ext_t.inv(fct[-1])))

def orbit_minpoly(v, ext):
    w = v; poly = [[1]]
    for _ in range(ext.deg):
        new = vf.pmul([[0], [1]], poly, ext)
        sub = vf.pmul([w], poly, ext)
        poly = vf.psub(new, sub, ext)
        w = ext.frob(w)
    return poly

gs = [orbit_minpoly(v, ext_t) for v in roots]
g1, g2 = gs
# F_p 系数提取（均为常数元素）
g1f = [c[0] for c in g1]; g2f = [c[0] for c in g2]
prod = mpmod.mmul(g1f, g2f, p)
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
fT = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(fT, p)
f43 = [g for k, g in sdf if k == 43][0]
print("deg g1/g2/prod/f43:", len(g1f)-1, len(g2f)-1, len(prod)-1, len(f43)-1, flush=True)
print("prod == f43:", mpmod.mmod(prod, p) == mpmod.mmod(f43, p), flush=True)
g12 = vf.pgcd(g1, g2, ext_t)
print("gcd(g1,g2) deg:", vf.pdeg(g12), flush=True)
