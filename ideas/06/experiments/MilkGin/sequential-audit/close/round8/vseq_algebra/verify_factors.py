# -*- coding: utf-8 -*-
"""核验结式因子：数值根 t*,s* 落在哪个因子；候选多项式次数/不可约。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (gA_x, gB_t, gB_s, F_m, F_n, F_V, xA, t, s, m, n, lam)

t_star = 0.29283146582607599
s_star = 0.86931768015850369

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

R1 = sp.expand(sp.resultant(H, Gs_num, xA))
R2 = sp.expand(sp.resultant(H, FV_num, xA))
def strip(PolyExpr, factor):
    P = sp.Poly(PolyExpr, t, s); f = sp.Poly(factor, t, s)
    q, rem = sp.div(P, f); assert rem == 0
    return q.as_expr()
R1p = strip(R1, t - s); R2p = strip(R2, t - s)

for elim, var, star in ((s, t, t_star), (t, s, s_star)):
    R = sp.expand(sp.resultant(R1p, R2p, elim))
    Rf = sp.factor_list(R)
    print(f"\n=== Res_{elim} (var={var.name}), root={star} ===")
    for gv, mult in Rf[1]:
        val = sp.N(gv.as_expr().subs(var, star), 30)
        gp = sp.Poly(gv.as_expr(), var)
        print(f"  deg={gp.degree():2d} mult={mult} resid={float(abs(val)):.3e}")
        if abs(val) < 1e-6:
            print("    coeffs desc:", [str(c) for c in gp.all_coeffs()])
            f2 = sp.factor_list(gv.as_expr(), domain=sp.QQ)
            print("    QQ factor:", [(g.degree(), m) for g, m in f2[1]])
