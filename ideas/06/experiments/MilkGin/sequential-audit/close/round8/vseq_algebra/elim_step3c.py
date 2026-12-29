# -*- coding: utf-8 -*-
"""剥离公共因子 (t-s) 后继续结式链；记录次数/字节/耗时与中间因子。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (gA_x, gB_t, gB_s, F_m, F_n, F_V, xA, t, s, m, n, lam)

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
    P = sp.Poly(PolyExpr, t, s)
    f = sp.Poly(factor, t, s)
    q, rem = sp.div(P, f)
    assert rem == 0, "not divisible"
    return q.as_expr()

R1p = strip(R1, t - s)
R2p = strip(R2, t - s)
for nm, P in (("R1'", R1p), ("R2'", R2p)):
    pp = sp.Poly(P, t, s)
    print(f"{nm}: deg t={pp.degree(t)} s={pp.degree(s)} bytes={len(str(P))}")

t0 = time.time()
for var in (s, t):
    R = sp.expand(sp.resultant(R1p, R2p, var))
    print(f"\nRes_{var}(R1',R2') bytes={len(str(R))} time={time.time()-t0:.1f}s")
    Rf = sp.factor_list(R)
    print("  content:", Rf[0], "factors:")
    for gv, mult in Rf[1]:
        print("   mult", mult, "bytes", len(str(gv)), "expr=", gv)
