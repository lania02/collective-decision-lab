import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""精化根、打印 Hessian 余量与不同半宽下的区间证据。"""
import sys, os
from fractions import Fraction as F
import numpy as np
from scipy.optimize import root
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as sp
from exact_static import peval, grad

M = F(369,10000); N = F(11963,20000)
polys = [sp.E_poly(a, M, N) for a in range(4)]

def gn(p, r):
    return np.array([float(peval(gg, r)) for gg in grad(p)])

roots = {}
for a, p in enumerate(polys):
    x0 = np.array([0.064]*3) if a == 0 else np.array([0.869,0.293,0.293])
    r = root(lambda r: gn(p, r), x0, method='hybr', options={'xtol':1e-16})
    if np.all((r.x > -1e-9) & (r.x < 1+1e-9)):
        roots[a] = r.x
        print(f"chamber {a}: {np.round(r.x,10)} E={peval_np(p,r.x) if False else ''}")

def peval_np(p, r):
    return sum(float(v)*r[0]**i*r[1]**j*r[2]**k for (i,j,k),v in p.items())

for a, x in roots.items():
    p = polys[a]
    print(f"chamber {a}: root={np.round(x,10)} E={peval_np(p,x):.10f} |grad|={np.linalg.norm(gn(p,x)):.2e}")
    g = grad(p); H = [[peval(grad(g[t])[u], [F(v) for v in x]) for u in range(3)] for t in range(3)]
    Hn = np.array([[float(v) for v in row] for row in H])
    print("  eig H:", np.round(np.linalg.eigvalsh(Hn),6))
