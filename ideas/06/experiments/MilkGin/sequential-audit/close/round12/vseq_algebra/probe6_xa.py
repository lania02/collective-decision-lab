# -*- coding: utf-8 -*-
"""R12 探针 6：g48(β,xA) 在 L_t 上的 DDA h1 旁证（限时）；不做 Res_t 重结式。

只读 R9 xA48 / R10 json；记录 gmpy2/flint 缺失。
"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf

# 依赖核查
for mod in ("gmpy2", "flint"):
    try:
        __import__(mod)
        print(f"dep {mod}: present", flush=True)
    except ImportError:
        print(f"dep {mod}: absent", flush=True)

p = 163
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
xA, t = sp.symbols("xA t")
G = sp.Poly(g48, xA, t)
print(f"g48 deg_xA={G.degree(xA)} deg_t={G.degree(t)} bytes={len(g48txt)}", flush=True)

ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

d = G.as_dict()
lv = []
maxj = max(jj for (_, jj) in d)
for j in range(maxj + 1):
    ci = {i: c for (i, jj), c in d.items() if jj == j}
    asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
    lv.append(ext_t.reduce(mpmod.mmod(asc, p)))
print(f"g48(β,xA) deg_xA={vf.pdeg(lv)}", flush=True)

t0 = time.time()
dda = vf.dda(lv, ext_t, max_k=1)
print(f"L_t g48 DDA h1={dda[0][1]} {time.time()-t0:.1f}s", flush=True)
