# -*- coding: utf-8 -*-
"""R12 探针 2c：核验线性因子根与 Frobenius 轨道。"""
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
print("h1 factors:")
for fct in parts:
    print("  ", fct, flush=True)

for fct in parts:
    if len(fct) == 1: continue
    a, b = fct[-1], fct[0]
    vi = ext_t.mul(ext_t.mul(b, [p - 1]), ext_t.inv(a))
    # 求值 fct(vi)
    val = ext_t.add(ext_t.mul(a, vi), b)
    print(f"root={vi} fct(vi)={val} len={len(val)}", flush=True)
    # Frobenius 轨道长度：连续取 p 次幂直到回到 vi
    w = vi; seen = []
    for j in range(1, 44):
        w = ext_t.pow(w, p)
        if w == vi:
            print(f"  orbit length={j}", flush=True); break
    else:
        print("  orbit not closed in 43", flush=True)
