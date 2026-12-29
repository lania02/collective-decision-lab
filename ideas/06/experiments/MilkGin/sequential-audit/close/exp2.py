import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Optimize (m,n) for symmetric sequential strategy; also decode LP z for comparison."""
import numpy as np, sys
from scipy.optimize import minimize
sys.path.insert(0, _os.path.join(_ROOT, "close"))
from exp1 import supE, E_batch, grid

def f(x):
    m, n = x
    if not (0 <= m <= 1 and 0 <= n <= 1): return 1.0
    b, _ = supE(m, n, N=25)
    return b

best = None
for m0 in [0.0, 0.01, 0.02, 0.03]:
    for n0 in [0.55, 0.6, 0.65]:
        r = minimize(f, [m0, n0], method='Nelder-Mead', options=dict(xatol=1e-10, fatol=1e-12, maxiter=400))
        if best is None or r.fun < best.fun: best = r
m, n = best.x
print("opt m,n =", m, n, "val", best.fun)
b, pts = supE(m, n, N=41)
print("refined sup", b)
for v, p in pts[:5]: print("  ", v, p)

# decode LP z
z = np.load(_os.path.join(_ROOT, "seq", "cutplane_z.npy"))
N1, N2 = 3, 18
Z3 = z[1+N1+N2:1+N1+N2+144].reshape(3,2,3,2,4)
np.set_printoptions(precision=4, suppress=True)
for c1 in range(1):
    for x1 in range(2):
        for c2 in range(3):
            for x2 in range(2):
                print("c1",c1,"x1",x1,"c2",c2,"x2",x2, Z3[c1,x1,c2,x2])
z1 = z[1:4]; print("z1", z1)
print("z2", z[4:22].reshape(3,2,3))