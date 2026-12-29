# -*- coding: utf-8 -*-
"""R9 探针 4：S=Res_xA(H,H_V)；与 R1' 配对消 s，再与 Pt* 消 t，逐步记规模/耗时。"""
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

t0 = time.time()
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
print("setup", round(time.time()-t0, 1), "bytes H_V=", len(str(SV)))

# R8 R1' / R2'
t1 = time.time()
R1 = sp.expand(sp.resultant(H, Gs_num, xA))
R2 = sp.expand(sp.resultant(H, FV_num, xA))
def strip(P, factor):
    pp = sp.Poly(P, t, s); f = sp.Poly(factor, t, s)
    q, rem = sp.div(pp, f); assert rem == 0
    return q.as_expr()
R1p = strip(R1, t - s); R2p = strip(R2, t - s)
print("R1'/R2' rebuilt", round(time.time()-t1, 1),
      "bytes", len(str(R1p)), len(str(R2p)))

# S = Res_xA(H, H_V)
t2 = time.time()
S = sp.expand(sp.resultant(H, SV, xA))
Sp = sp.Poly(S, t, s, V)
print("S=Res_xA(H,H_V) time", round(time.time()-t2, 1),
      "deg t/s/V:", Sp.degree(t), Sp.degree(s), Sp.degree(V), "bytes", len(str(S)))

# 剥 (t-s) 若可除
q, rem = sp.div(Sp, sp.Poly(t - s, t, s, V))
print("S divisible by (t-s)?", rem == 0)
if rem == 0:
    S = q.as_expr()

t3 = time.time()
K = sp.expand(sp.resultant(R1p, S, s))
Kp = sp.Poly(K, t, V)
print("K=Res_s(R1',S) time", round(time.time()-t3, 1),
      "deg t/V:", Kp.degree(t), Kp.degree(V), "bytes", len(str(K)))

jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
tstar = mp.mpf("0.292831465826075993"); Vstar = mp.mpf("0.082622665854870200")
print("K(t*,V*) =", sp.N(Kp.as_expr().subs({t: tstar, V: Vstar}), 10))

t4 = time.time()
T = sp.expand(sp.resultant(Pt.as_expr(), K, t))
Tp = sp.Poly(sp.expand(T), V)
print("T=Res_t(Pt*,K) time", round(time.time()-t4, 1),
      "deg V:", Tp.degree(V), "bytes", len(str(Tp.as_expr())))
if Tp.degree() <= 200:
    ff = sp.factor_list(Tp.as_expr(), domain=sp.QQ)
    print("content", ff[0], "factors:", [(g.degree(), m) for g, m in ff[1]])
    for gv, mult in ff[1]:
        val = abs(sp.N(gv.as_expr().subs(V, Vstar), 30))
        print("  deg", gv.degree(), "mult", mult, "|P(V*)|=", sp.N(val, 3))
print("total", round(time.time()-t0, 1), "s")
