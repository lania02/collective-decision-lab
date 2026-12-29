import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Locate float sup over full cube; flag points outside D."""
import numpy as np, sys
sys.path.insert(0, _os.path.join(_ROOT, "close"))
from exp3 import E_batch
from scipy.optimize import minimize
from fractions import Fraction as F

mA, nB = float(F(369,10000)), float(F(59815,100000))
g = np.linspace(0,1,41)
X = np.stack(np.meshgrid(g,g,g,indexing='ij'),-1).reshape(-1,3)
v = E_batch(X, mA, nB, 1-nB)
top = np.argsort(-v)[:30]
def inD(p):
    return min(p[0]-p[1]-p[2], p[1]-p[0]-p[2], p[2]-p[0]-p[1]) >= -1-1e-9
for i in top:
    print(f"v={v[i]:.9f} inD={inD(X[i])} p={np.round(X[i],5)}")

# refine top points unconstrained
print("\nSLSQP unconstrained from top:")
for i in top[:10]:
    r = minimize(lambda r: -E_batch(r, mA, nB, 1-nB)[0], X[i], method='SLSQP',
                 bounds=[(0,1)]*3, options=dict(ftol=1e-16, maxiter=300))
    print(f"  v={-r.fun:.9f} inD={inD(r.x)} p={np.round(r.x,5)}")
