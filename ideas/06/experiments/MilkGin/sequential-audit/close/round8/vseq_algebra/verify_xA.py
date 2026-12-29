# -*- coding: utf-8 -*-
"""R8：提取 xA 侧候选多项式（Res_t(Gs,FV) 19 次因子），高精度核验与不可约。"""
import os, sys, json, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod
from kkt_system import gA_x, gB_t, gB_s, F_m, F_n, F_V, xA, t, s, m, n, lam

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
xA_star = mp.mpf("0.0641943875173785029858924451024")
s_star = mp.mpf("0.869317680158503693373797002923")
cand = []
for gv, mult in Rf[1]:
    gp = sp.Poly(gv.as_expr(), xA, s)
    val = sp.N(gv.as_expr().subs({xA: xA_star, s: s_star}), 40)
    resid = float(abs(val))
    cand.append((gp.degree(xA), gp.degree(s), mult, resid, gv.as_expr()))
cand.sort(key=lambda r: r[3])
for da, ds, mult, resid, ex in cand:
    print(f"deg xA={da:2d} s={ds:2d} mult={mult} resid={resid:.3e}")

# 取 19 次因子，对 s 做结式得单变量 xA 候选
da, ds, mult, resid, ex = cand[0]
if da == 19:
    RxA = sp.expand(sp.resultant(H, ex, s))
    Rf2 = sp.factor_list(RxA)
    print("\nRes_s(H, 19-factor) factors:")
    for gv, m2 in Rf2[1]:
        gp = sp.Poly(gv.as_expr(), xA)
        val = sp.N(gv.as_expr().subs(xA, xA_star), 40)
        print(f"  deg={gp.degree():2d} mult={m2} resid={float(abs(val)):.3e}")
        if gp.degree() > 1:
            ff = sp.factor_list(gv.as_expr(), domain=sp.QQ)
            print("    QQ factors:", [(g.degree(), mm) for g, mm in ff[1]])
            coeffs = [int(c) for c in gp.all_coeffs()]
            for p in (7, 19, 23):
                f = mpmod.mmod(list(reversed(coeffs)), p)
                sdf = mpmod.distinct_degree(f, p)
                print(f"    mod {p} deg-partition:", [k for k, _ in sdf])
