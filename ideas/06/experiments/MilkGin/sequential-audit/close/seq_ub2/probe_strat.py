import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Optimize symmetric 2-param strategy: leaf A mA*MAJ+(1-mA)/2(J_j+J_l);
leaf B nB*MAJ+(1-nB)*J_third (v=0). Report float sup over D and over cube."""
import numpy as np, sys
sys.path.insert(0, _os.path.join(_ROOT, "close"))
from exp3 import E_batch, grid
from scipy.optimize import minimize

cons_D = [{'type':'ineq','fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0}]

def supE(mA, nB, domain='D', Ngrid=33, ntop=40):
    G = grid(Ngrid) if domain == 'D' else None
    if G is None:
        g = np.linspace(0,1,Ngrid); X = np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
        G = X
    v = E_batch(G, mA, nB, 1-nB)
    best = v.max()
    cons = cons_D if domain == 'D' else []
    for si in np.argsort(-v)[:ntop]:
        r2 = minimize(lambda r: -E_batch(r, mA, nB, 1-nB)[0], G[si], method='SLSQP',
                      bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-16, maxiter=300))
        if -r2.fun > best + 1e-14: best = -r2.fun
    return best

def obj(x):
    mA, nB = x
    if not (0 <= mA <= 1 and 0 <= nB <= 1): return 1.0
    return supE(mA, nB, Ngrid=17, ntop=12)

best = None
for x0 in [(0.0369, 0.59815), (1/27, 0.6), (0.03, 0.6), (0.05, 0.55), (0.04, 0.62)]:
    r = minimize(obj, x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-11, maxiter=200))
    print("start", x0, "->", np.round(r.x,6), r.fun, flush=True)
    if best is None or r.fun < best.fun: best = r

mA, nB = best.x
print("BEST", mA, nB, "D sup", supE(mA, nB, 'D', 33, 40), "cube sup", supE(mA, nB, 'cube', 25, 20))

# rational candidates: denominators
from fractions import Fraction as F
print("\nrational candidates:")
res = []
for m, n in [(F(367,10000), F(59816,100000)), (F(367,10000), F(598,1000)),
             (F(3668,100000), F(59816,100000)), (F(1,27), F(3,5)),
             (F(369,10000), F(59815,100000)), (F(37,1000), F(598,1000)),
             (F(368,10000), F(598,1000)), (F(367,10000), F(599,1000)),
             (F(367,10000), F(597,1000))]:
    sD = supE(float(m), float(n), 'D', 33, 40)
    sC = supE(float(m), float(n), 'cube', 25, 20)
    res.append((str(m), str(n), sD, sC))
    print(f"  mA={m} nB={n} Dsup={sD:.9f} cubeSup={sC:.9f}")
