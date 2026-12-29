# -*- coding: utf-8 -*-
"""R8 步骤 3：r-only 三式符号结式链探测，记录每步次数/字节/耗时。

变量顺序候选：先消 xA（H 对 xA 线性），再消 s（或 t）。
"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)

# 消 m,n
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

for nm, P in (("H", H), ("Gs", Gs_num), ("FV", FV_num)):
    pp = sp.Poly(sp.expand(P), xA, t, s)
    print(f"{nm}: deg xA={pp.degree(xA)} t={pp.degree(t)} s={pp.degree(s)} "
          f"bytes={len(str(P))}")

def stage(name, f, var):
    t0 = time.time()
    R = sp.resultant(f[0], f[1], var)
    dt = time.time() - t0
    Rp = sp.Poly(sp.expand(R), [q for q in (xA, t, s) if q != var])
    print(f"[Res_{var} {name}] time={dt:.1f}s deg t={Rp.degree(t)} s={Rp.degree(s)} "
          f"bytes={len(str(R))}")
    return sp.expand(R)

t0 = time.time()
R1 = stage("H,Gs", (H, Gs_num), xA)
R2 = stage("H,FV", (H, FV_num), xA)
print("stage2a: Res_s(R1,R2)")
R3a = sp.resultant(R1, R2, s)
R3a = sp.expand(R3a)
print("  bytes=", len(str(R3a)), "time=", round(time.time()-t0, 1), "s")
