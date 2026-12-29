# -*- coding: utf-8 -*-
"""R9 探针 8：定位 poly_audit 内挂起步骤。"""
import os, sys, json, time
import sympy as sp
import mpmath as mp

_HERE = os.path.dirname(os.path.abspath(__file__))
_R8 = os.path.join(os.path.dirname(_HERE), "..", "round8", "vseq_algebra")
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
t = sp.Symbol("t")
P = sp.Poly.from_list(ct, t, domain=sp.QQ)
print("deg", P.degree())

t0 = time.time()
ff = sp.factor_list(P.as_expr(), domain=sp.QQ)
print("factor_list", round(time.time()-t0, 1), "s", [(sp.Poly(gv, t).degree(), m) for gv, m in ff[1]])

t0 = time.time()
Pd = sp.diff(P.as_expr(), t)
gsq = sp.gcd(P.as_expr(), sp.Poly(Pd, t).as_expr())
print("gcd squarefree", round(time.time()-t0, 1), "s deg", sp.Poly(gsq, t).degree())

t0 = time.time()
print("count_roots 0,1:", P.count_roots(0, 1), round(time.time()-t0, 1), "s")

t0 = time.time()
star = mp.mpf("0.292831465826075993")
f = sp.lambdify(t, P.as_expr(), "mpmath")
roots = []
for i in range(2000):
    x0 = mp.mpf(i/2000); x1 = mp.mpf((i+1)/2000)
    try:
        if f(x0)*f(x1) < 0:
            roots.append(mp.findroot(f, (x0, x1)))
    except Exception:
        pass
print("grid roots", len(roots), round(time.time()-t0, 1), "s")

t0 = time.time()
a = sp.Rational(mp.nstr(star-mp.mpf("0.05"), 30))
b = sp.Rational(mp.nstr(star+mp.mpf("0.05"), 30))
print("count_roots(a,b):", P.count_roots(a, b), round(time.time()-t0, 1), "s")
