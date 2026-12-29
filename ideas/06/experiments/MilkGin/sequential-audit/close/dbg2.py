import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import sys, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, _os.path.join(_ROOT, "close"))
import scan_kappa as sk, cutplane_seq as cp
np.set_printoptions(precision=6, suppress=True)
k=1.52
t,s,z = sk.solve_seq(k, N=55, NW=22, iters=30)
G = sk.grid_k(120, k)
v = cp.batch_E(z, G)
print("t",t,"s",s,"grid120 sup",v.max(),"at",G[v.argmax()])
for i in np.argsort(-v)[:5]:
    print(" top", v[i], G[i])
# SLSQP from top
def f(r): return -cp.batch_E(z, np.asarray(r).reshape(1,3))[0]
cons = sk.cons_k(k)
for i in np.argsort(-v)[:5]:
    r2 = minimize(f, G[i], method='SLSQP', bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=300))
    r = r2.x; d = sk.dmat(r.reshape(1,3))[0]
    print(" SLSQP val", -r2.fun, "r", r, "feas d", d[1:].max()-k)
