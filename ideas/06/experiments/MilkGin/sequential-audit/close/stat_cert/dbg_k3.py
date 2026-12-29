import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""调试：不同半宽下 GS Newton 的 N 是否落入 X。"""
import sys, os
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import stat_cert as sc
import seq_poly as sp

for h in [F(1,10**4), F(5,10**5), F(3,10**5), F(2,10**5)]:
    for enc in sc.ENCLOSURES:
        p = sc.POLYS[enc["chamber"]]
        g = sc.grad(p); H = sc.hessian_polys(p)
        X = [sc.IV(c-h, c+h) for c in enc["center"]]
        N, xhat, Fhat, Y = sc.gs_newton(X, g, H)
        contains = all(X[t].contains(N[t]) for t in range(3))
        inter = all(X[t].overlaps(N[t]) for t in range(3))
        print(f"h={float(h):.0e} ch{enc['chamber']} N⊂X={contains} N∩X≠∅={inter} "
              f"N rad={[float(N[t].hi-N[t].lo)/2 for t in range(3)]} Xrad={float(h)}")
