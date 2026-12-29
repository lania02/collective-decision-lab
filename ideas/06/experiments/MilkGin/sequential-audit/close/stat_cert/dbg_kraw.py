import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Krawczyk 调试：K(X)=x̂−YF̂+(I−YJ(X))(X−x̂)，检查 K⊆X。"""
import sys, os
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import stat_cert as sc
from exact_static import peval, grad

def krawczyk(X, g_poly, H_poly, refine=True):
    xhat = [b.mid() for b in X]
    Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
    Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
    Y = sc.frac_inv3(Jhat)
    if refine:  # 一步有理 Newton 精化中心
        xhat = [xhat[t] - sum(Y[t][k]*Fhat[k] for k in range(3)) for t in range(3)]
        Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
        Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
        Y = sc.frac_inv3(Jhat)
    DH = [[[peval(grad(H_poly[t][u])[v], xhat) for v in range(3)] for u in range(3)] for t in range(3)]
    JX = [[None]*3 for _ in range(3)]
    for t in range(3):
        for u in range(3):
            s = sc.IV(Jhat[t][u], Jhat[t][u])
            for v in range(3):
                s = s + F(DH[t][u][v]) * (X[v] - sc.IV(xhat[v], xhat[v]))
            JX[t][u] = s
    M = [[sc.IV(F(0),F(0)) for _ in range(3)] for _ in range(3)]
    for t in range(3):
        for u in range(3):
            acc = sc.IV(F(1 if t==u else 0), F(1 if t==u else 0))
            for kk in range(3):
                acc = acc - Y[t][kk]*JX[kk][u]
            M[t][u] = acc
    K = []
    for t in range(3):
        s = sc.IV(xhat[t], xhat[t])
        for kk in range(3):
            s = s - Y[t][kk]*Fhat[kk]
        for u in range(3):
            s = s + M[t][u]*(X[u]-sc.IV(xhat[u],xhat[u]))
        K.append(s)
    return K, xhat, Fhat, M

for h in [F(1,10**4), F(5,10**5), F(2,10**5), F(1,10**5)]:
    for enc in sc.ENCLOSURES:
        p = sc.POLYS[enc["chamber"]]
        g = grad(p); H = sc.hessian_polys(p)
        X = [sc.IV(c-h,c+h) for c in enc["center"]]
        K, xhat, Fhat, M = krawczyk(X, g, H)
        contains = all(X[t].contains(K[t]) for t in range(3))
        print(f"h={float(h):.0e} ch{enc['chamber']} K⊆X={contains} Fhat={[float(v) for v in Fhat]}")
        for t in range(3):
            print(f"   K[{t}]={K[t]}  X[{t}]={X[t]}")
