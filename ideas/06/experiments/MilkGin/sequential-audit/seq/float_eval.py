# -*- coding: utf-8 -*-
"""Float evaluator + optimizer for symmetric sequential policy (probe, not certificate)."""
import numpy as np
from scipy.optimize import minimize

C = 0.2

def acc(r):
    r = np.atleast_2d(np.asarray(r, float))
    r1, r2, r3 = r[:,0], r[:,1], r[:,2]
    maj = 1 - C*(r1+r2+r3)
    a1 = 1-C+C*(r1-r2-r3); a2 = 1-C+C*(r2-r1-r3); a3 = 1-C+C*(r3-r1-r2)
    return np.stack([maj, a1, a2, a3], axis=1)

def regret(r):
    a = acc(r); return a.max(axis=1, keepdims=True) - a

def E_policy(r, m, n):
    """r: array (3,) or (N,3). symmetric policy params m (L2 MAJ), n (L4 MAJ)."""
    r = np.atleast_2d(np.asarray(r, float))
    out = np.zeros(len(r))
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        reg = regret(r)  # (N,4)
        ri = r[:, i]; rj = r[:, j]; rl = r[:, l]
        # x1=1, self
        e1 = ri * (ri*reg[:, i+1] + (1-ri)*(m*reg[:,0] + (1-m)/2*reg[:,j+1] + (1-m)/2*reg[:,l+1]))
        # x1=0, split half between j,l
        e2 = (1-ri)*0.5*(
            rj*reg[:,j+1] + (1-rj)*(n*reg[:,0] + (1-n)*reg[:,l+1])
          + rl*reg[:,l+1] + (1-rl)*(n*reg[:,0] + (1-n)*reg[:,j+1]))
        out += e1 + e2
    return out/3

def worst(rng, m, n, gridN=60):
    G = np.linspace(0,1,gridN)
    R = np.array(np.meshgrid(G,G,G,indexing='ij')).reshape(3,-1).T
    a = acc(R)
    ok = a[:,1:].min(axis=1) >= 0.6-1e-12
    R = R[ok]
    vals = E_policy(R, m, n)
    return vals.max(), R[vals.argmax()]

def feasible(x):
    return 0.8+0.2*min(x[0]-x[1]-x[2], x[1]-x[0]-x[2], x[2]-x[0]-x[1])-0.6

def maximize_E(m, n, starts):
    best=-1; bestp=None
    cons=[{'type':'ineq','fun':feasible}]
    for s in starts:
        r=minimize(lambda x: -E_policy(x.reshape(1,3),m,n)[0], s, method='SLSQP',
                   bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15,maxiter=300))
        v=-r.fun
        if v>best: best,bestp=v,r.x
    return best,bestp

if __name__=='__main__':
    import sys
    for m,n in [(0.0,0.6),(0.037,0.598),(0.0,0.598),(0.037,0.6)]:
        w,p=worst(None,m,n)
        print(f"m={m} n={n} grid sup={w:.7f} pt={np.round(p,4)}")
    # starts
    G=np.linspace(0,1,20); R=np.array(np.meshgrid(G,G,G,indexing='ij')).reshape(3,-1).T
    a=acc(R); ok=a[:,1:].min(axis=1)>=0.6-1e-12; R=R[ok]
    def obj(par):
        m,n=par
        v,_=maximize_E(m,n,R[np.argsort(-E_policy(R,m,n))[:8]])
        return v
    res=minimize(obj,[0.02,0.6],method='Nelder-Mead',options=dict(xatol=1e-5,fatol=1e-6,maxiter=80))
    print("optimized m,n=",res.x, "sup=",res.fun)
