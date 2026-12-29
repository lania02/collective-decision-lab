# -*- coding: utf-8 -*-
"""R8 核验：43 次候选多项式实根、Newton 细化、xA 侧因子定位。"""
import os, sys, time, json
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import gA_x, gB_t, gB_s, F_m, F_n, F_V, xA, t, s, m, n, lam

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

# t / s 43 次多项式（来自 json 核验）
jt = json.load(open(os.path.join(_HERE, "vseq_r8.json")))["candidates"]["t"][0]
js = json.load(open(os.path.join(_HERE, "vseq_r8.json")))["candidates"]["s"][0]
Pt = sp.Poly.from_list([int(c) for c in jt["coeffs_desc"]], t, domain=sp.QQ)
Ps = sp.Poly.from_list([int(c) for c in js["coeffs_desc"]], s, domain=sp.QQ)

def real_roots(P, var, lo=0, hi=1, ngrid=2000):
    f = sp.lambdify(var, P.as_expr(), "mpmath")
    roots = []
    for i in range(ngrid):
        x0 = mp.mpf(lo + (hi-lo)*i/ngrid)
        x1 = mp.mpf(lo + (hi-lo)*(i+1)/ngrid)
        try:
            if f(x0) * f(x1) < 0:
                r = mp.findroot(f, (x0, x1))
                roots.append(r)
        except Exception:
            pass
    return roots

mp.mp.dps = 60
for nm, P, var, star in (("t", Pt, t, mp.mpf("0.29283146582607599337")),
                          ("s", Ps, s, mp.mpf("0.86931768015850369337"))):
    roots = real_roots(P, var)
    near = [r for r in roots if abs(r-star) < mp.mpf("1e-4")]
    print(f"{nm}: total real roots in [0,1] = {len(roots)}, near star = {len(near)}")
    for r in roots:
        print("   root", mp.nstr(r, 18))
    if near:
        print(f"   P({mp.nstr(near[0], 20)}) =", mp.nstr(abs(P.as_expr().subs(var, near[0])), 6))

# xA 侧：Res_t(Gs,FV) 因子定位
Rt = sp.expand(sp.resultant(Gs_num, FV_num, t))
Rf = sp.factor_list(Rt)
xA_star = 0.0641943875173785
print("\nRes_t(Gs,FV) factors vs xA*:")
for gv, mult in Rf[1]:
    gp = sp.Poly(gv.as_expr(), xA, s)
    val = sp.N(gv.as_expr().subs({xA: xA_star, s: 0.8693176801585037}), 30)
    print(f"  deg xA={gp.degree(xA):2d} deg s={gp.degree(s):2d} mult={mult} resid={float(abs(val)):.3e}")
