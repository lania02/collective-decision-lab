import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, numpy as np
from scipy.optimize import linprog, minimize
sys.path.insert(0, _ROOT); 
import seq.cutplane_seq as cp

def dvals(R):
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    return np.stack([1-r1+r2+r3, 1-r2+r1+r3, 1-r3+r1+r2],axis=1)

def grid_k(N,k):
    g=np.linspace(0,1,N)
    R=np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
    return R[dvals(R).max(1)<=k+1e-12]

def solve_seq(k, iters=30, NW=25, NF=41):
    W=grid_k(NW,k); GRID=grid_k(NF,k); GRID2=grid_k(51,k)
    for it in range(iters):
        rows=np.zeros((len(W),cp.NV)); reg=cp.reg_vec(W)
        for i in range(len(W)): rows[i]=cp.world_row(W[i],reg[i])
        cobj=np.zeros(cp.NV); cobj[cp.VIDX]=1
        res=linprog(cobj,A_ub=rows,b_ub=np.zeros(len(W)),A_eq=cp.AEQ,b_eq=cp.BEQ,bounds=[(0,None)]*cp.NV,method='highs')
        z=res.x; v=res.fun
        vals=cp.batch_E(z,GRID); s=vals.max(); pt=GRID[vals.argmax()]
        vals2=cp.batch_E(z,GRID2); s2=vals2.max(); pt2=GRID2[vals2.argmax()]
        if s2>s: s,pt=s2,pt2
        cons=[{'type':'ineq','fun': lambda r,k=k: 0.8+0.2*(min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]))-0.6}]
        for si in np.argsort(-vals2)[:8]:
            try:
                r2=minimize(lambda r: -cp.batch_E(z,r.reshape(1,3))[0],GRID2[si],method='SLSQP',bounds=[(0,1)]*3,constraints=cons,options=dict(ftol=1e-15,maxiter=200))
            except Exception: continue
            if -r2.fun>s+1e-14: s=-r2.fun; pt=r2.x
        if s-v<1e-10: break
        W=np.vstack([W,pt.reshape(1,3)])
    return v,s,z,pt,len(W)

def show(z):
    z1=z[1:4]; print(' root c1:',np.round(z1,4))
    for c1 in range(3):
        for x1 in range(2):
            row=[]
            for c2 in range(3):
                row.append(z[cp.idx2(c1,x1,c2)])
            print(f'  c1={c1} x1={x1}: P(c2)={np.round(np.array(row)/max(sum(row),1e-12),4)}  mass={sum(row):.4f}')
            for c2 in range(3):
                m2=z[cp.idx2(c1,x1,c2)]
                if m2<1e-9: continue
                for x2 in range(2):
                    acts=[z[cp.idx3(c1,x1,c2,x2,a)]/m2 for a in range(4)]
                    print(f'      leaf (x1={x1},c2={c2},x2={x2}): P(a)={np.round(acts,4)}')

if __name__=='__main__':
    for ks in sys.argv[1:]:
        k=float(ks)
        v,s,z,pt,nw=solve_seq(k)
        print(f'k={k}: Fq_lp/c={v/0.2:.5f} sup/c={s/0.2:.5f} at {np.round(pt,4)} nW={nw}')
        show(z)
