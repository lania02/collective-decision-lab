# -*- coding: utf-8 -*-
"""R10 探针：V 链模 p 诊断。QQ 先算 R1p、S；逐 p 降模后算 K_p、T_p，
报告 gcd/退化/次数。定位 K_p=0 的素数与非退化素数。"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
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

jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json"), encoding="utf-8"))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)

t0=time.time()
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t-s, t, s))
if rem == 0: R1p = q
Sq = sp.expand(sp.resultant(H, SV, xA))
SqP = sp.Poly(Sq, t, s, V)
print(f"QQ R1p deg=({R1p.degree(t)},{R1p.degree(s)})  S deg=({SqP.degree(t)},{SqP.degree(s)},{SqP.degree(V)})  {time.time()-t0:.1f}s", flush=True)

def dg(P,q):
    d=P.degree(q); return None if d==sp.S.Infinity or d<0 else int(d)

primes = [7, 19, 23, 31, 41, 53, 67, 83, 101, 163, 421, 443, 521, 607, 1229, 1289]
for p in primes:
    t0=time.time()
    try:
        dom=sp.GF(p)
        r1 = sp.Poly(R1p.as_expr(), t, s, domain=dom)
        s1 = sp.Poly(SqP.as_expr(), t, s, V, domain=dom)
        g = sp.gcd(r1, s1)
        gdeg = (dg(g,t), dg(g,s))
        K = sp.resultant(r1, s1, s)
        Kp = sp.Poly(K, t, V, domain=dom)
        Kzero = Kp.is_zero or Kp.degree(t) < 0
        if not Kzero:
            Pt_p = sp.Poly(Pt.as_expr(), t, domain=dom)
            T = sp.resultant(Pt_p, Kp, t)
            Tp = sp.Poly(T, V, domain=dom)
            tdeg = dg(Tp, V)
            print(f"p={p:5d} gcd_deg={gdeg} K=({dg(Kp,t)},{dg(Kp,V)}) T_V={tdeg} {time.time()-t0:.1f}s", flush=True)
        else:
            print(f"p={p:5d} gcd_deg={gdeg} K=ZERO {time.time()-t0:.1f}s", flush=True)
    except Exception as e:
        print(f"p={p:5d} FAIL {type(e).__name__}: {e} {time.time()-t0:.1f}s", flush=True)
