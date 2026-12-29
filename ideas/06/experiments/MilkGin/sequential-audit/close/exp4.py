import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
import numpy as np, sys
sys.path.insert(0, _os.path.join(_ROOT, "close"))
from exp3 import E_batch, grid
from scipy.optimize import minimize

def supE(mA, nB, w, Ngrid=33, ntop=40, verbose=False):
    G = grid(Ngrid)
    v = E_batch(G, mA, nB, w)
    best = v.max(); where = [tuple(G[v.argmax()])]
    cons = [{'type':'ineq','fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0}]
    for si in np.argsort(-v)[:ntop]:
        r2 = minimize(lambda r: -E_batch(r, mA, nB, w)[0], G[si], method='SLSQP',
                      bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-16, maxiter=300))
        if -r2.fun > best + 1e-14:
            best = -r2.fun; where=[tuple(np.round(r2.x,6))]
        elif -r2.fun > best - 1e-13:
            where.append(tuple(np.round(r2.x,6)))
    if verbose: print("  argmax pts:", where[:6])
    return best

if __name__ == "__main__":
    for (mA,nB,w) in [(0.0369,0.59815,0.40185), (1/27,0.6,0.4), (0.0518,0.59713,0.40287)]:
        b = supE(mA,nB,w, Ngrid=33, ntop=40, verbose=True)
        print(f"mA={mA:.5f} nB={nB:.5f} w={w:.5f} sup={b:.9f}")