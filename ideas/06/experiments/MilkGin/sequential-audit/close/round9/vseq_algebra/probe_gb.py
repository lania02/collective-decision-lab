# -*- coding: utf-8 -*-
"""R9 探针 5：模素数 Groebner 基——维数、标准单项式计数、V 单变量多项式次数。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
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

E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)

print("H bytes", len(str(H)), "Gs", len(str(Gs_num)), "FV", len(str(FV_num)),
      "SV", len(str(SV)))

for p in (2, 3, 5, 7, 11, 13):
    t0 = time.time()
    try:
        I = sp.groebner([sp.Poly(H, xA, t, s, domain=sp.GF(p)),
                         sp.Poly(Gs_num, xA, t, s, domain=sp.GF(p)),
                         sp.Poly(FV_num, xA, t, s, domain=sp.GF(p))],
                        xA, t, s, order="lex")
        gb = I.polys
        nstd = len(I.monoms()) if hasattr(I, "monoms") else "?"
        # 维数：最后一个多项式是否含自由变量
        print(f"\np={p} GB({len(gb)} polys) time={time.time()-t0:.1f}s")
        for g in gb:
            print("   ", g.as_expr(), "deg", {q.name: g.degree(q) for q in (xA, t, s)})
    except Exception as e:
        print(f"p={p} GB err: {type(e).__name__} {e}")
