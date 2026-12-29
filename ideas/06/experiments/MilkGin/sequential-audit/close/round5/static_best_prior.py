import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, itertools, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, _ROOT); sys.path.insert(0, _os.path.join(_ROOT,'static'))
import certify_static as cs
C=0.2
DES=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def acc(R):
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    return np.stack([1-C*(r1+r2+r3),0.8+C*(r1-r2-r3),0.8+C*(r2-r1-r3),0.8+C*(r3-r1-r2)],axis=1)
def reg(R):
    a=acc(R); return a.max(1,keepdims=True)-a
def probs(R,d):
    if d[0]==d[1]:
        ri=R[:,d[0]]; return np.stack([(1-ri)**2,2*ri*(1-ri),ri**2],axis=1)
    ri,rj=R[:,d[0]],R[:,d[1]]; return np.stack([(1-ri)*(1-rj),(1-ri)*rj,ri*(1-rj),ri*rj],axis=1)
def Emat(W):
    G=reg(W); rows=[]; names=[]
    for d in DES:
        P=probs(W,d); no=P.shape[1]
        for rule in itertools.product(range(4),repeat=no):
            E=np.zeros(len(W))
            for o in range(no): E+=P[:,o]*G[:,rule[o]]
            rows.append(E); names.append((d,rule))
    return np.array(rows), names
def grid_k(N,k):
    g=np.linspace(0,1,N); R=np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
    d=np.stack([1-R[:,0]+R[:,1]+R[:,2],1-R[:,1]+R[:,0]+R[:,2],1-R[:,2]+R[:,0]+R[:,1]],axis=1)
    return R[d.max(1)<=k+1e-12]
if __name__=='__main__':
  for k in [1.60,1.61,1.62,1.625]:
    W=grid_k(31,k); E,names=Emat(W); ns,nw=E.shape
    cobj=np.zeros(nw+1); cobj[-1]=-1
    Aub=np.hstack([-E, np.ones((ns,1))]); bub=np.zeros(ns)
    Aeq=np.zeros((1,nw+1)); Aeq[0,:nw]=1; beq=np.array([1.0])
    bounds=[(0,None)]*nw+[(None,None)]
    res=linprog(cobj,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=bounds,method='highs')
    lam=res.x[:nw]; v=res.x[-1]
    sup=lam>1e-12
    print(f'k={k}: best prior value/c={v/0.2:.5f} (plat={2*k-3:.3f}) support={sup.sum()} worlds:')
    for i in np.where(sup)[0]: print('   ',np.round(W[i],4), round(lam[i],5))

