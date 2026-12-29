import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Probe 2: precise roots, symmetry residuals, extra-root grid scan, 3-param float sup."""
import sys, os
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as sp
from exact_static import peval, grad
from scipy.optimize import root

M = F(369, 10000); N = F(11963, 20000)
polys = [sp.E_poly(a, M, N) for a in range(4)]

def peval_np(p, r):
    return sum(float(v)*r[0]**i*r[1]**j*r[2]**k for (i,j,k), v in p.items())
def grad_poly(p, r):
    return np.array([float(peval_np(gg, r)) for gg in grad(p)])

# precise roots
for a, p in enumerate(polys):
    x0 = np.array([0.064]*3) if a == 0 else np.array([0.869,0.293,0.293])
    r = root(lambda r: grad_poly(p, r), x0, method='hybr', options={'xtol':1e-14})
    print(f"chamber {a}: root={np.round(r.x,8)} E={peval_np(p,r.x):.10f} |grad|={np.linalg.norm(r.fun):.2e}")

# dense grid scan for any other roots (hybr from each grid point, keep distinct)
grid = np.linspace(0.02, 0.95, 12)
roots_found = []
for a, p in enumerate(polys):
    for x1 in grid:
        for x2 in grid:
            for x3 in grid:
                x0 = np.array([x1,x2,x3])
                try:
                    r = root(lambda r: grad_poly(p, r), x0, method='hybr')
                except Exception:
                    continue
                if r.success and np.all((r.x > -1e-8) & (r.x < 1+1e-8)):
                    if np.linalg.norm(r.fun) < 1e-7:
                        roots_found.append((a, np.round(r.x,5)))
uniq = sorted(set((a, tuple(x)) for a, x in roots_found))
print("\ndistinct roots from grid scan:", len(uniq))
for a, x in uniq: print(" ", a, x)

# 3-param family float sup (exp3): optimize mA, nB, w with v=1-nB-w
sys.path.insert(0, _os.path.join(_ROOT, "close"))
from exp3 import E_batch, grid
from scipy.optimize import minimize
G = grid(25)
def sup3(x):
    mA, nB, w = x
    if not (0<=mA<=1 and 0<=nB<=1 and 0<=w<=1 and nB+w<=1): return 1.0
    v = E_batch(G, mA, nB, w)
    best = v.max()
    cons = [{'type':'ineq','fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1])+1.0}]
    for si in np.argsort(-v)[:10]:
        r2 = minimize(lambda r: -E_batch(r, mA, nB, w)[0], G[si], method='SLSQP',
                      bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
        if -r2.fun > best: best = -r2.fun
    return best
best = None
for x0 in [(0.0369,0.59815,0.40185),(0.03,0.55,0.45),(0.04,0.6,0.35)]:
    rr = minimize(sup3, x0, method='Nelder-Mead', options={'xatol':1e-6,'fatol':1e-10,'maxiter':120})
    print("3-param start", x0, "->", np.round(rr.x,6), "sup=", rr.fun)
    if best is None or rr.fun < best.fun: best = rr
print("BEST 3-param:", np.round(best.x,6), best.fun)
