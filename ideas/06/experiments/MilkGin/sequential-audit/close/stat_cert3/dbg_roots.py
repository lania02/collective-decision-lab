# -*- coding: utf-8 -*-
"""定位有理 3 参策略的世界驻点（float 探针）。"""
import os, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import root

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _ROOT); sys.path.insert(0, _HERE)
from poly3 import E_poly3
from exact_static import peval, grad

MA = F(36883, 10**6)
NB = F(11963, 20000)
WB = F(8037, 20000)
print("v =", F(1) - NB - WB)
polys = [E_poly3(a, MA, NB, WB) for a in range(4)]

def gn(p, r): return np.array([float(peval(gg, r)) for gg in grad(p)])
def peval_np(p, r):
    return sum(float(v)*r[0]**i*r[1]**j*r[2]**k for (i,j,k), v in p.items())

for a, p in enumerate(polys):
    for x0 in ([0.064]*3, [0.869,0.293,0.293], [0.293,0.869,0.293], [0.293,0.293,0.869]):
        rr = root(lambda r: gn(p, r), x0, method='hybr', options={'xtol': 1e-13, 'maxiter': 500})
        inside = np.all((rr.x > -1e-8) & (rr.x < 1+1e-8))
        print(f"chamber {a} x0={x0} success={rr.success} msg={rr.message[:40]} root={np.round(rr.x,8)} "
              f"E={peval_np(p, rr.x):.10f} |grad|={np.linalg.norm(rr.fun):.2e} inside={inside}")
