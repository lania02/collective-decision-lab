# -*- coding: utf-8 -*-
"""R9 探针 9：提取 H_s 的 48 次 xA 候选因子，检查是否单变量、次数/残差/QQ 分解。"""
import os, sys, json, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)
A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [f for f, _ in fac if f not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
FV_num, _ = sp.fraction(sp.together(F_V.subs(sub_mn)))

Rt = sp.expand(sp.resultant(Gs_num, FV_num, t))
Rf = sp.factor_list(Rt)
f19 = None
for gv, mult in Rf[1]:
    gp = sp.Poly(gv.as_expr(), xA, s)
    if gp.degree(xA) == 19:
        f19 = gv.as_expr()
print("F19 bytes", len(str(f19)))

t0 = time.time()
Hs = sp.expand(sp.resultant(H, f19, s))
print("Res_s(H,F19) time", round(time.time()-t0, 1), "bytes", len(str(Hs)))
hf = sp.factor_list(Hs)
star = {xA: mp.mpf("0.0641943875173785029858924451024"),
        t: mp.mpf("0.29283146582607599337251205789"),
        s: mp.mpf("0.869317680158503693373797002923")}
for gv, mult in hf[1]:
    pp = sp.Poly(gv.as_expr(), xA, t, s)
    val = abs(sp.N(gv.as_expr().subs(star), 30))
    print("deg xA/t/s:", pp.degree(xA), pp.degree(t), pp.degree(s), "mult", mult,
          "bytes", len(str(gv)), "resid", sp.N(val, 3))
    if pp.degree(xA) == 48:
        ff = sp.factor_list(gv.as_expr(), domain=sp.QQ)
        print("  QQ factors:", [(sp.Poly(g2, xA).degree(), m2) for g2, m2 in ff[1]])
        g48 = gv.as_expr()
# 模 p 探测 Res_t(Pt*, g48) 次数（先 mod 7/19/23）
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
for p in (7, 19, 23):
    dom = sp.GF(p)
    try:
        Ptp = sp.Poly(Pt.as_expr(), t, domain=dom)
        g48p = sp.Poly(g48, xA, t, domain=dom)
        Rx = sp.expand(sp.resultant(Ptp, g48p, t))
        RxP = sp.Poly(Rx, xA, domain=dom)
        d = RxP.degree(xA)
        print(f"mod {p}: Res_t(Pt*, g48) deg xA=", None if d < 0 else d)
    except Exception as e:
        print(f"mod {p} err: {type(e).__name__} {e}")
