# -*- coding: utf-8 -*-
"""R12 探针 3：模 p=163 在 L_t=F_p[β]/(Pt_p) 内求解 KKT 剩余变量（xA,s,V），
目标是取得 V* 支的剩余映射；先看 R1p(β,s) 在 L_t 上的 s 根分布。

只读 R10 json；符号重建 H/Gs/SV/R1p（R10 同款）。
"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n,
                        xA, t, s, m, n, lam)

t0 = time.time()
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
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)
print(f"符号重建 H/Gs/SV {time.time()-t0:.1f}s", flush=True)

R1q = sp.expand(sp.resultant(H, Gs_num, xA))
R1p = sp.Poly(R1q, t, s)
q, rem = sp.div(R1p, sp.Poly(t - s, t, s))
if rem == 0: R1p = q
print(f"R1p deg_t={R1p.degree(t)} deg_s={R1p.degree(s)}", flush=True)

p = 163
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

# R1p(β,s)：把 t=β 代入，R1p 作为 s 的多项式，系数 ∈ L_t
R1d = R1p.as_expr().as_poly(t, s).as_dict()
# 按 s 次分组
def eval_poly_at_beta(poly, var_eval, ext):
    """poly ∈ QQ[t,s]；在 t=β 处求值，返回 L_t[s] 升幂列表。"""
    dd = poly.as_dict()
    lv = []
    maxj = max(jj for (_, jj) in dd)
    for j in range(maxj + 1):
        ci = {i: c for (i, jj), c in dd.items() if jj == j}
        asc_t = [int(ci.get(i, 0) % 1) if False else int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
        lv.append(ext.reduce(mpmod.mmod(asc_t, p)))
    return lv

R1p_lv = eval_poly_at_beta(R1p, ext_t, ext_t)
print(f"R1p(β,s) deg_s={vf.pdeg(R1p_lv)}", flush=True)
t1 = time.time()
dda = vf.dda(R1p_lv, ext_t, max_k=2)
print(f"L_t 上 R1p DDA h_r={[(r, d) for r, d in dda]} {time.time()-t1:.1f}s", flush=True)
