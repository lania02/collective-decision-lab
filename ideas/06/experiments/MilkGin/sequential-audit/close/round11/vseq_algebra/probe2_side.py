# -*- coding: utf-8 -*-
"""R11 探针 2：s 侧关系多项式 S'(s,V)=Res_t(R1',S) 可行性；g48 结构复核。
"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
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
E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)

t0 = time.time()
R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t - s, t, s))
if rem == 0: R1p = q
Sq = sp.expand(sp.resultant(H, SV, xA))
SqP = sp.Poly(Sq, t, s, V)
qs, rems = sp.div(SqP, sp.Poly(t - s, t, s, V))
if rems == 0: SqP = qs
print(f"R1'=({R1p.degree(t)},{R1p.degree(s)}) S=({SqP.degree(t)},{SqP.degree(s)},{SqP.degree(V)}) {time.time()-t0:.1f}s", flush=True)

# s 侧：Res_t(R1', S)
t0 = time.time()
try:
    Ls = sp.expand(sp.resultant(R1p.as_expr(), SqP.as_expr(), t))
    Lsp = sp.Poly(Ls, s, V)
    print(f"Res_t(R1',S): deg_s={Lsp.degree(s)} deg_V={Lsp.degree(V)} bytes={len(str(Ls))} {time.time()-t0:.1f}s", flush=True)
except Exception as e:
    print(f"Res_t FAIL {type(e).__name__}: {e} {time.time()-t0:.1f}s", flush=True)

# g48 复核
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
G48 = sp.Poly(g48, xA, t)
print(f"g48 deg_xA={G48.degree(xA)} deg_t={G48.degree(t)} bytes={len(g48txt)}", flush=True)
d48 = G48.as_dict()
ts = sorted({j for (i, j) in d48})
print("g48 t-exps:", ts, flush=True)
