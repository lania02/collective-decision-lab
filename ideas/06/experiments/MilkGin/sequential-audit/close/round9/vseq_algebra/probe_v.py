# -*- coding: utf-8 -*-
"""R9 探针：重建 r-only 系统，检查 V=E0A 消 m,n 后的有理函数规模与各步耗时。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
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
print("m_sol bytes", len(str(mn[0])), " n_sol bytes", len(str(mn[1])))

lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [f for f, _ in fac if f not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
FV_num, _ = sp.fraction(sp.together(F_V.subs(sub_mn)))
print("H/Gs/FV bytes:", len(str(H)), len(str(Gs_num)), len(str(FV_num)),
      " time", round(time.time()-t0, 1))

# V = E0A 消 m,n 后的有理式
E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
pA = sp.Poly(sp.expand(Av), xA, t, s)
pB = sp.Poly(sp.expand(Bv), xA, t, s)
print("\nE0A fraction: A deg", {q.name: pA.degree(q) for q in (xA, t, s)},
      " bytes", len(str(Av)))
print("E0A fraction: B deg", {q.name: pB.degree(q) for q in (xA, t, s)},
      " bytes", len(str(Bv)))
print("B =", Bv)

E3_sub = sp.together(E3B.subs(sub_mn))
A3, B3 = sp.fraction(E3_sub)
print("\nE3B fraction: A3 deg", {q.name: sp.Poly(sp.expand(A3), xA, t, s).degree(q)
      for q in (xA, t, s)}, " bytes", len(str(A3)))
print("E3B fraction: B3 bytes", len(str(B3)))

# 数值核验
root = {xA: 0.0641943875173785, t: 0.292831465826076, s: 0.869317680158504,
        m: 0.03667873707622578, n: 0.5981640076321051}
print("\nE0A(root) =", sp.N(E0A.subs(root), 20))
print("E3B(root) =", sp.N(E3B.subs(root), 20))
print("E0A frac(root) =", sp.N(E0_sub.subs({xA: root[xA], t: root[t], s: root[s]}), 20))

# R1/R2 耗时复测
t1 = time.time()
R1 = sp.expand(sp.resultant(H, Gs_num, xA))
R2 = sp.expand(sp.resultant(H, FV_num, xA))
print("\nRes_xA time", round(time.time()-t1, 1), "bytes R1/R2:", len(str(R1)), len(str(R2)))

def strip(PolyExpr, factor):
    P = sp.Poly(PolyExpr, t, s); f = sp.Poly(factor, t, s)
    q, rem = sp.div(P, f); assert rem == 0
    return q.as_expr()

R1p = strip(R1, t - s); R2p = strip(R2, t - s)
print("R1p/R2p bytes:", len(str(R1p)), len(str(R2p)))
t2 = time.time()
Pt = sp.expand(sp.resultant(R1p, R2p, s))
Ps = sp.expand(sp.resultant(R1p, R2p, t))
print("Res_s/t time", round(time.time()-t2, 1), "bytes:", len(str(Pt)), len(str(Ps)))
print("total", round(time.time()-t0, 1), "s")
