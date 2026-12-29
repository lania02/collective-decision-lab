# -*- coding: utf-8 -*-
"""R11 探针 4：T163 43 组拆分为两个 43 次不可约因子，HP 求值定位 V* 支；
s 侧 Ls(s,V) 在 L_s 上的 h_1 DDA。
"""
import os, sys, time, json
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _HERE)
import modpoly as mpmod
import vfield as vf
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n,
                        xA, t, s, m, n, lam)

mp.mp.dps = 120
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
print("V_acc", mp.nstr(V_acc, 20), flush=True)

# ---- T163 拆分 ----
p = 163
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
f = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(f, p)
print("SDF:", [(k, len(g) - 1) for k, g in sdf], flush=True)
f43 = [g for k, g in sdf if k == 43][0]
parts = mpmod.cz_split(f43, p, 43)
print("43 group split:", [len(q) - 1 for q in parts], flush=True)

def horner_asc(poly, x):
    r = mp.mpf(0)
    for c in reversed(poly):
        r = r * x + mp.mpf(int(c))
    return r

for i, q in enumerate(parts):
    val = abs(horner_asc(q, V_acc))
    print(f"f{i+1} deg={len(q)-1} |F_i(V_acc)|={mp.nstr(val, 4)}", flush=True)

# ---- s 侧关系多项式 ----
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
Lsp = sp.Poly(Ls, s, V)
print(f"Ls deg_s={Lsp.degree(s)} deg_V={Lsp.degree(V)} bytes={len(str(Ls))} {time.time()-t0:.1f}s", flush=True)

cs = [int(c) for c in jr10["audit"]["s"]["coeffs_desc"]]
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)
Ps_asc = list(reversed([int(c) for c in Ps.all_coeffs()]))
exts = vf.ExtF(Ps_asc, p)
print("ext_s deg", exts.deg, flush=True)

d = Lsp.as_dict()
vs = sorted({j for (i, j) in d})
Ls_lv = []
for j in range(max(vs) + 1):
    ci = {i: c for (i, jj), c in d.items() if jj == j}
    asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
    Ls_lv.append(exts.reduce(mpmod.mmod(asc, p)))
print("Ls_lv deg_V", vf.pdeg(Ls_lv), flush=True)
t0 = time.time()
print("s-side DDA h1:", vf.dda(Ls_lv, exts, max_k=1), f"{time.time()-t0:.1f}s", flush=True)
