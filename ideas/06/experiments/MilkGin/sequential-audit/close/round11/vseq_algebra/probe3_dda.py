# -*- coding: utf-8 -*-
"""R11 探针 3：K_p 在 L_t=F_p[t]/(Pt_p) 上的 DDA，判定线性因子。"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _HERE)
import modpoly as mpmod
import vfield as vf

t, V = sp.symbols("t V")
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
K = sp.Poly(sp.sympify(Ktxt), t, V)
d = K.as_dict()

p = 163
Pt_asc = list(reversed([int(c) for c in Pt.all_coeffs()]))
ext = vf.ExtF(Pt_asc, p)
print("ext deg", ext.deg, "f lc", ext.f[-1], flush=True)

# K -> L[V]
Klv = []
js = sorted({j for (i, j) in d})
for j in range(max(js) + 1):
    coeff_i = {i: c for (i, jj), c in d.items() if jj == j}
    asc = [int(coeff_i.get(i, 0)) for i in range(max(coeff_i) + 1)] if coeff_i else [0]
    el = ext.reduce(mpmod.mmod(asc, p))
    Klv.append(el)
    print(f"V^{j}: L-elem deg={len(el)-1} zero={el==[0]}", flush=True)

print("K_lv deg_V", vf.pdeg(Klv), flush=True)
t0 = time.time()
dda = vf.dda(Klv, ext, max_k=1)
print(f"DDA {time.time()-t0:.1f}s:", dda, flush=True)
