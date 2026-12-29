# -*- coding: utf-8 -*-
"""R10 探针 v2：QQ 重建 R1p/S/K 落盘；测最终 T=Res_t(Pt,K) 可行性；
再测降模后的 T_p=Res_t(Pt_p,K_p)（避开慢的多元 GF gcd/resultant 链）。"""
import os, sys, time, json
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

mp.mp.dps = 120
FUN = [sp.lambdify(SYMS, e, "mpmath") for e in EQ]
guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
for _ in range(20):
    fy = [mp.mpf(f(*y)) for f in FUN]
    if mp.norm(fy, 2) < mp.mpf("1e-100"): break
    JF = [[sp.lambdify(SYMS, sp.diff(e, v), "mpmath") for v in SYMS] for e in EQ]
    A = mp.matrix([[mp.mpf(g(*y)) for g in row] for row in JF])
    dy = mp.lu_solve(A, mp.matrix([-v for v in fy]))
    y = [y[i] + dy[i] for i in range(6)]
hp = dict(zip(SYMS, y))
V_acc = mp.mpf(sp.N(E0A.subs(hp), 100))
print("V_acc", mp.nstr(V_acc, 20), flush=True)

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
qs, rems = sp.div(SqP, sp.Poly(t-s, t, s, V))
if rems == 0: SqP = qs
print(f"R1p=({R1p.degree(t)},{R1p.degree(s)}) S=({SqP.degree(t)},{SqP.degree(s)},{SqP.degree(V)}) {time.time()-t0:.1f}s", flush=True)

t0=time.time()
Kq = sp.expand(sp.resultant(R1p, SqP, s))
Kp = sp.Poly(Kq, t, V)
print(f"QQ K deg_t={Kp.degree(t)} deg_V={Kp.degree(V)} bytes={len(str(Kq))} {time.time()-t0:.1f}s", flush=True)
Kval = abs(sp.N(Kp.as_expr().subs({t: hp[t], V: V_acc}), 100))
print("K eval hp =", mp.nstr(Kval, 4), flush=True)
open(os.path.join(_HERE, "K_expr.txt"), "w", encoding="utf-8").write(str(Kq))

# 模 p 最终步：K_p=K mod p；T_p=Res_t(Pt_p,K_p)
for p in (7, 163, 421, 521):
    t0=time.time()
    try:
        dom=sp.GF(p)
        Kpp = sp.Poly(Kq, t, V, domain=dom)
        Pt_p = sp.Poly(Pt.as_expr(), t, V, domain=dom)
        T = sp.resultant(Pt_p, Kpp, t)
        Tp = sp.Poly(T, V, domain=dom)
        d = Tp.degree(V)
        print(f"p={p} Kzero={Kpp.is_zero} K=({Kpp.degree(t)},{Kpp.degree(V)}) T_V={None if d<0 or d==sp.S.Infinity else d} {time.time()-t0:.1f}s", flush=True)
    except Exception as e:
        print(f"p={p} FAIL {type(e).__name__}: {e} {time.time()-t0:.1f}s", flush=True)
