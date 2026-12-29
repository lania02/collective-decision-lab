# -*- coding: utf-8 -*-
import os, sys
import sympy as sp
_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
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
Hexpr = [f for f, _ in fac if f not in (xA-1, 2*xA-1)][0]
print("Hexpr =", Hexpr)
P = sp.Poly(Hexpr, xA, t, s)
print("gens", P.gens)
print("coeff xA:", P.coeff_monomial(xA))
print("coeff const:", P.coeff_monomial(1))
print("as expr collect xA:", sp.collect(Hexpr, xA))
