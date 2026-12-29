# -*- coding: utf-8 -*-
"""R12 探针 2d：用 β 生成元检验 orbit_minpoly 是否等于 Pt_p 本身。"""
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
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)
pt_asc = list(reversed([int(c) for c in Pt.all_coeffs()]))
ext_t = vf.ExtF(pt_asc, p)

beta = [0, 1]
def orbit_minpoly(v, ext):
    w = v
    poly = [[1]]
    for j in range(ext.deg):
        new = vf.pmul([[0], [1]], poly, ext)
        sub = vf.pmul([w], poly, ext)
        poly = vf.psub(new, sub, ext)
        w = ext.frob(w)
    return poly

g = orbit_minpoly(beta, ext_t)
gconst = [c[0] if len(c) == 1 else None for c in g]
print("g asc:", gconst, flush=True)
print("Pt asc:", pt_asc, flush=True)
print("equal:", gconst == pt_asc, flush=True)

# 直接用 sympy 检验 Pt_p 不可约（参照 R9）
import sympy as sp2
pt_poly = sp2.Poly(Pt.as_expr(), sp2.symbols("t"), modulus=p)
print("sympy factor:", sp2.factor_list(pt_poly.as_expr(), modulus=p)[1][:2], flush=True)
