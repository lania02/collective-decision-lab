# -*- coding: utf-8 -*-
"""R10 探针：xA 48 二元因子降模消 t，测 Res_t(Pt,g48) 次数/耗时。"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
sys.path.insert(0, _R7)
xA, t, s = sp.symbols("xA t s")

jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json"), encoding="utf-8"))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)

g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
G = sp.Poly(g48, xA, t)
print("g48 deg_xA=", G.degree(xA), "deg_t=", G.degree(t), "bytes=", len(g48txt), flush=True)

for p in (163,):
    t0=time.time()
    try:
        dom=sp.GF(p)
        Gp = sp.Poly(g48, xA, t, domain=dom)
        Pt_p = sp.Poly(Pt.as_expr(), xA, t, domain=dom)
        Rx = sp.resultant(Pt_p, Gp, t)
        Rxp = sp.Poly(Rx, xA, domain=dom)
        d = Rxp.degree(xA)
        print(f"p={p} Res_t(Pt,g48) deg_xA={None if d<0 or d==sp.S.Infinity else d} zero={Rxp.is_zero} {time.time()-t0:.1f}s", flush=True)
    except Exception as e:
        print(f"p={p} FAIL {type(e).__name__}: {e} {time.time()-t0:.1f}s", flush=True)
