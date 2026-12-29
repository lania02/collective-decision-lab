import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
import sys, os
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import seq_poly as sp
from exact_static import peval, grad
exec(open(os.path.join(BASE, "close", "stat_cert", "stat_cert.py")).read().split("def main()")[0])

M = F(369,10000); N = F(11963,20000)
p = sp.E_poly(0, M, N)
g = grad(p)
H_poly = hessian_polys(p)
xmid = [F(64159,1000000)]*3
h = F(1,1000)
X = [IV(xmid[i]-h, xmid[i]+h) for i in range(3)]
K, xhat, Fhat, Y = krawczyk(X, g, H_poly)
print("xhat", [float(v) for v in xhat])
print("Fhat", [float(v) for v in Fhat])
print("X", [str(b) for b in X])
print("K", [str(k) for k in K])
for t in range(3):
    print(f"coord {t}: X.lo={float(X[t].lo)} K.lo={float(K[t].lo)} K.hi={float(K[t].hi)} X.hi={float(X[t].hi)} contains={X[t].contains(K[t])}")
print("K radius:", [float(K[t].hi-K[t].lo)/2 for t in range(3)])
# detailed corr
DX = [X[i]-IV(xhat[i],xhat[i]) for i in range(3)]
print("DX", [str(d) for d in DX])
for t in range(3):
    for kk in range(3):
        row = IV(F(0),F(0))
        for u in range(3):
            row = row + JX[kk][u]*DX[u]
        print(f"Y[{t}][{kk}]={float(Y[t][kk]):.4f} row={row} yrow={Y[t][kk]*row}")
print("H_poly[0][0] items:", list(H_poly[0][0].items()))
print("peval H00:", peval(H_poly[0][0], xmid))
JX = [[poly_iv(H_poly[t][u], X) for u in range(3)] for t in range(3)]
for t in range(3):
    print("JX row", t, [str(j) for j in JX[t]])
