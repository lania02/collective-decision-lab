import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, numpy as np
from scipy.optimize import linprog, minimize
sys.path.insert(0, _os.path.join(_ROOT,'static'))
import static_best_prior as sbp

def dmax(r,k):
    return max(1-r[0]+r[1]+r[2],1-r[1]+r[0]+r[2],1-r[2]+r[0]+r[1])-k

def solve(k, verbose=True):
    g=np.linspace(0,1,25)
    R=np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
    d=np.stack([1-R[:,0]+R[:,1]+R[:,2],1-R[:,1]+R[:,0]+R[:,2],1-R[:,2]+R[:,0]+R[:,1]],axis=1)
    W=list(R[d.max(1)<=k+1e-12])
    g2=np.linspace(0,1,51)
    R2=np.stack(np.meshgrid(g2,g2,g2,indexing='ij'),axis=-1).reshape(-1,3)
    d2=np.stack([1-R2[:,0]+R2[:,1]+R2[:,2],1-R2[:,1]+R2[:,0]+R2[:,2],1-R2[:,2]+R2[:,0]+R2[:,1]],axis=1)
    G2=R2[d2.max(1)<=k+1e-12]
    cons=[{'type':'ineq','fun': lambda r,k=k: -dmax(r,k)}]
    Eg,_=sbp.Emat(G2)
    for it in range(30):
        Wn=np.array(W); E,names=sbp.Emat(Wn); ns,nw=E.shape
        cobj=np.zeros(ns+1); cobj[-1]=1
        Aub=np.hstack([E.T, -np.ones((nw,1))]); bub=np.zeros(nw)
        Aeq=np.zeros((1,ns+1)); Aeq[0,:ns]=1; beq=np.array([1.0])
        res=linprog(cobj,A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=beq,bounds=[(0,None)]*ns+[(None,None)],method='highs')
        p=res.x[:ns]; v=res.x[-1]
        vals=(p[:,None]*E).sum(0)
        # refine max: SLSQP from top W points and grid points
        vg=p@Eg
        best=vg.max(); pt=G2[vg.argmax()]
        for i0 in np.argsort(-vg)[:6]:
            try:
                r=minimize(lambda r: -(p@sbp.Emat(r.reshape(1,3))[0].ravel()), G2[i0], method='SLSQP', bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15,maxiter=300))
                if -r.fun>best and dmax(r.x,k)<=1e-8: best=-r.fun; pt=r.x
            except Exception: pass
        if verbose: print(f' it{it}: LP v/c={v/0.2:.6f} sup/c={best/0.2:.6f} pt={np.round(pt,4)} nW={nw}')
        if best-v<1e-10: break
        W.append(pt)
    return v/0.2, best/0.2, p, np.array(W)

if __name__=='__main__':
    for ks in sys.argv[1:]:
        k=float(ks); v,s,p,W=solve(k,verbose=False)
        print(f'k={k}: F_s in [{v:.6f},{s:.6f}] (LP={v:.6f} sup={s:.6f}) plat={2*k-3:.4f}')


