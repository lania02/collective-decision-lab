# -*- coding: utf-8 -*-
"""R11 探针 7：严格判据——
  1) K(t,V) 在 QQ(t)[V] 是否有线性因子（V∈Q(t*) 判据）；
  2) Ls(s,V) 在 QQ(s)[V] 是否有线性因子（V∈Q(s*) 判据）；
  3) g48(t,xA) 在 QQ(t)[xA] 因子次数（xA∈Q(t*) 判据）。
"""
import os, sys, time, json
import sympy as sp
from sympy.polys.domains import QQ

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R9 = os.path.join(_EXP, "close", "round9", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n,
                        xA, t, s, m, n, lam)

jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
V = sp.Symbol("V")

# ---- 1. K over QQ(t)[V] ----
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
K = sp.sympify(Ktxt)
Ft = QQ.frac_field(t)
Pk = sp.Poly(K, V, domain=Ft)
ff = sp.factor_list(Pk.as_expr(), domain=Ft)
print("K over QQ(t)[V]:", [(sp.Poly(g.as_expr(), V).degree(), m) for g, m in ff[1]],
      "deg_V=", Pk.degree(), flush=True)

# ---- 重建 R1'/S/Ls ----
def cm(e, q):
    return sp.Poly(e, m, n).coeff_monomial(q)

A = sp.Matrix([[cm(e, q) for q in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [x for x, _ in fac if x not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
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
Ls = sp.expand(sp.resultant(R1p.as_expr(), SqP.as_expr(), t))
print(f"Ls rebuilt {time.time()-t0:.1f}s", flush=True)

# ---- 2. Ls over QQ(s)[V] ----
Fs = QQ.frac_field(s)
Pls = sp.Poly(Ls, V, domain=Fs)
ff2 = sp.factor_list(Pls.as_expr(), domain=Fs)
print("Ls over QQ(s)[V]:", [(sp.Poly(g.as_expr(), V).degree(), m) for g, m in ff2[1]],
      "deg_V=", Pls.degree(), flush=True)

# ---- 3. g48 over QQ(t)[xA] ----
g48txt = open(os.path.join(_R9, "xA48_bivariate.txt"), encoding="utf-8").read().splitlines()[1]
g48 = sp.sympify(g48txt)
Pg = sp.Poly(g48, xA, domain=Ft)
ff3 = sp.factor_list(Pg.as_expr(), domain=Ft)
print("g48 over QQ(t)[xA]:", [(sp.Poly(g.as_expr(), xA).degree(), m) for g, m in ff3[1]],
      "deg_xA=", Pg.degree(), flush=True)
