import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""调试：仿射 Taylor 区间评估 J(X)，看 ρ 是否 <1。"""
import sys, os
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import stat_cert as sc
from exact_static import peval, grad

def gs_affine(X, g_poly, H_poly):
    xhat = [b.mid() for b in X]
    Fhat = [F(peval(g_poly[t], xhat)) for t in range(3)]
    Jhat = [[F(peval(H_poly[t][u], xhat)) for u in range(3)] for t in range(3)]
    Y = sc.frac_inv3(Jhat)
    # DH: H 为仿射，DH 常数
    DH = [[[peval(grad(H_poly[t][u])[v], xhat) for v in range(3)] for u in range(3)] for t in range(3)]
    JX = [[None]*3 for _ in range(3)]
    for t in range(3):
        for u in range(3):
            s = sc.IV(Jhat[t][u], Jhat[t][u])
            for v in range(3):
                s = s + F(DH[t][u][v]) * (X[v] - sc.IV(xhat[v], xhat[v]))
            JX[t][u] = s
    YJ = [[sc.IV(F(0),F(0)) for _ in range(3)] for _ in range(3)]
    for t in range(3):
        for u in range(3):
            acc = sc.IV(F(0),F(0))
            for kk in range(3):
                acc = acc + Y[t][kk]*JX[kk][u]
            YJ[t][u] = acc
    Xnew = list(X); N=[]
    for t in range(3):
        s = sc.IV(xhat[t],xhat[t])
        for kk in range(3):
            s = s - Y[t][kk]*Fhat[kk]
        for u in range(3):
            Xu = Xnew[u] if u<t else X[u]
            s = s - YJ[t][u]*(Xu-sc.IV(xhat[u],xhat[u]))
        N.append(s); Xnew[t] = X[t].inter(s)
    return N

for h in [F(1,10**4), F(5,10**5), F(2,10**5)]:
    for enc in sc.ENCLOSURES:
        p = sc.POLYS[enc["chamber"]]
        g = sc.grad(p); H = sc.hessian_polys(p)
        X = [sc.IV(c-h,c+h) for c in enc["center"]]
        N = gs_affine(X, g, H)
        contains = all(X[t].contains(N[t]) for t in range(3))
        print(f"h={float(h):.0e} ch{enc['chamber']} N⊂X={contains} Nrad={[float(N[t].hi-N[t].lo)/2 for t in range(3)]}")
