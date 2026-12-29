import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, itertools, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, _os.path.join(_ROOT,'static'))
import static_best_prior as sbp
C=0.2

def boundary_worlds(k, N=24):
    h=k-1; pts=set(); g=[i/N for i in range(N+1)]
    for i in range(3):
        j,l=[x for x in range(3) if x!=i]
        for a in g:
            for b in g:
                c=a+b-h   # r_j+r_l-r_i = h  -> r_i = r_j+r_l-h
                if c<-1e-12 or c>1+1e-12: continue
                r=[0,0,0]; r[j]=a; r[l]=b; r[i]=c
                d=[1-r[0]+r[1]+r[2],1-r[1]+r[0]+r[2],1-r[2]+r[0]+r[1]]
                if max(d)<=k+1e-12: pts.add(tuple(round(x,10) for x in r))
    # add interior diagonal points (q,q,q)
    for q in g: pts.add((q,q,q))
    return np.array(sorted(pts))

if __name__=='__main__':
  for ks in sys.argv[1:]:
    k=float(ks); W=boundary_worlds(k)
    E,names=sbp.Emat(W); ns,nw=E.shape
    cobj=np.zeros(nw+1); cobj[-1]=-1
    Aub=np.hstack([-E, np.ones((ns,1))]); bub=np.zeros(ns)
    Aeq=np.zeros((1,nw+1)); Aeq[0,:nw]=1; beq=np.array([1.0])
    res=linprog(cobj,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*nw+[(None,None)],method='highs')
    lam=res.x[:nw]; v=res.x[-1]; sup=lam>1e-9
    print(f'k={k}: worlds={nw} best prior/c={v/0.2:.6f} (plat={2*k-3:.4f}) supp={sup.sum()}')
    for i in np.where(sup)[0]: print('   ',np.round(W[i],4), round(lam[i],5))
