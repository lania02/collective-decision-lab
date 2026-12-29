import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, itertools, numpy as np
from scipy.optimize import minimize
sys.path.insert(0, _os.path.join(_ROOT,'static'))
import static_best_prior as sbp

def L_of_prior(k, worlds, wts):
    E,_=sbp.Emat(np.array(worlds))
    vals=E @ np.array(wts)
    return float(vals.min())/0.2

def feas(r,k):
    if min(r)<0 or max(r)>1: return False
    r1,r2,r3=r
    return max(1-r1+r2+r3,1-r2+r1+r3,1-r3+r1+r2)<=k+1e-12

def orbit_plus(k, x):
    p,q,t=x; h=k-1
    W=[[h,p,p],[p,h,p],[p,p,h],[q,q,q]]; w=[(1-t)/3]*3+[t]
    return [r for r in W], w

def obj(x,k):
    p,q,t=x
    if not(0<=p<=1 and 0<=q<=1 and 0<=t<=1): return 0.0
    W,w=orbit_plus(k,x)
    if not all(feas(r,k) for r in W): return 0.0
    return -L_of_prior(k,W,w)

if __name__=='__main__':
  for ks in sys.argv[1:]:
    k=float(ks); best=None
    for x0 in [(1/3,0.01,0.1),(0.3,0.02,0.1),(0.4,0.01,0.05),(1/3,0.0,0.0),(0.33,0.05,0.2)]:
        r=minimize(obj,x0,args=(k,),method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-10,maxiter=400))
        if best is None or r.fun<best.fun: best=r
    p,q,t=best.x
    print(f'k={k}: best (p,q,t)=({p:.4f},{q:.4f},{t:.4f}) L/c={-best.fun:.6f} plat={2*k-3:.4f}')

