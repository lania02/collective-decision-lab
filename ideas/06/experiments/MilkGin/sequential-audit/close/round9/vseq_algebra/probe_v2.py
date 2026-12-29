# -*- coding: utf-8 -*-
"""R9 探针 2：V 的结式链（经 xA(t,s) 代入，P_s* 消 s，P_t* 消 t），记录规模/耗时。"""
import os, sys, json, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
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

# H 对 xA 线性 ⇒ xA(t,s)
Hexpr = sp.collect(H, xA)
c1 = Hexpr.coeff(xA); c0 = sp.expand(Hexpr.subs(xA, 0))
xA_sol = sp.simplify(-c0 / c1)
sub = {**sub_mn, xA: xA_sol}

E0_sub = sp.together(E0A.subs(sub))
Av, Bv = sp.fraction(E0_sub)
pA = sp.Poly(sp.expand(Av), t, s); pB = sp.Poly(sp.expand(Bv), t, s)
print("Ã deg", {q.name: pA.degree(q) for q in (t, s)}, "bytes", len(str(Av)),
      " B̃ deg", {q.name: pB.degree(q) for q in (t, s)}, "bytes", len(str(Bv)))

# R8 43 次因子系数（高→低）
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr8["irreducible_check"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)
print("Pt/Ps degree", Pt.degree(), Ps.degree(), " symbolic setup", round(time.time()-t0, 1))

V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)
pSV = sp.Poly(SV, t, s, V)
print("H_V deg", {q.name: pSV.degree(q) for q in (t, s, V)}, "bytes", len(str(SV)))

t1 = time.time()
RS = sp.expand(sp.resultant(Ps.as_expr(), SV, s))
RS = sp.Poly(RS, t, V)
print("\nRes_s(Ps*, H_V) time", round(time.time()-t1, 1),
      "deg t=", RS.degree(t), "deg V=", RS.degree(V), "bytes", len(str(RS.as_expr())))

t2 = time.time()
T = sp.expand(sp.resultant(Pt.as_expr(), RS.as_expr(), t))
T = sp.Poly(sp.expand(T), V)
print("Res_t(Pt*, RS) time", round(time.time()-t2, 1), "deg V=", T.degree(),
      "bytes", len(str(T.as_expr())))
if T.degree() <= 120:
    ff = sp.factor_list(T.as_expr(), domain=sp.QQ)
    print("content:", ff[0], " factors:", [(g.degree(), m) for g, m in ff[1]])
    Vstar = mp.mpf("0.0826226658548702")
    for gv, mult in ff[1]:
        val = abs(sp.N(gv.as_expr().subs(V, Vstar), 30))
        print("  deg", gv.degree(), "mult", mult, "|P(V*)|=", sp.N(val, 3))
print("total", round(time.time()-t0, 1), "s")
