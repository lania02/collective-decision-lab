# -*- coding: utf-8 -*-
"""General symmetric sequential strategy: params (mA, nB, w) where
leaf A (x1=1,x2=0): mA*MAJ + (1-mA)/2*(J_j + J_l)
leaf B (x1=0,c2, x2=0): nB*MAJ + w*J_third + (1-nB-w)*J_c2
leaf (x1=1,x2=1)->J_i ; (x1=0,x2=1)->J_{c2}
"""
import numpy as np
from scipy.optimize import minimize

C = 0.2

def E_batch(r, mA, nB, w, v=None):
    r = np.atleast_2d(r)
    if v is None: v = 1 - nB - w
    d = np.stack([r[:,0]+r[:,1]+r[:,2],
                  1 - r[:,0] + r[:,1] + r[:,2],
                  1 + r[:,0] - r[:,1] + r[:,2],
                  1 + r[:,0] + r[:,1] - r[:,2]], axis=1)
    R = C*(d - d.min(axis=1, keepdims=True))
    tot = np.zeros(len(r))
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        xi, xj, xl = r[:, i], r[:, j], r[:, l]
        Ri, Rj, Rl, R0 = R[:, i+1], R[:, j+1], R[:, l+1], R[:, 0]
        b1 = xi*(xi*Ri + (1-xi)*(mA*R0 + (1-mA)/2*(Rj+Rl)))
        # x1=0, c2=j branch: x2=j -> J_j ; x2=0 -> nB MAJ + w J_l + v J_j
        bj = xj*Rj + (1-xj)*(nB*R0 + w*Rl + v*Rj)
        bl = xl*Rl + (1-xl)*(nB*R0 + w*Rj + v*Rl)
        tot += b1 + (1-xi)*0.5*(bj+bl)
    return tot/3

def grid(N):
    g = np.linspace(0,1,N)
    X = np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
    ok = np.minimum.reduce([X[:,0]-X[:,1]-X[:,2], X[:,1]-X[:,0]-X[:,2], X[:,2]-X[:,0]-X[:,1]]) >= -1-1e-12
    return X[ok]

GR = grid(21)

def supE(mA, nB, w, Ngrid=None, ntop=8):
    G = GR if Ngrid is None else grid(Ngrid)
    v = E_batch(G, mA, nB, w)
    best = v.max()
    cons = [{'type':'ineq','fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0}]
    for si in np.argsort(-v)[:ntop]:
        r2 = minimize(lambda r: -E_batch(r, mA, nB, w)[0], G[si], method='SLSQP',
                      bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
        if -r2.fun > best: best = -r2.fun
    return best

if __name__ == "__main__":
    # symmetric average of LP vertex: mA ~ 0.0469; leaf B: from c2 branches
    def obj(x):
        mA, nB, w = x
        if not (0<=mA<=1 and nB>=0 and w>=0 and nB+w<=1): return 1.0
        return supE(mA, nB, w, Ngrid=15, ntop=5)
    best=None
    for x0 in [(0.047, 0.3, 0.3), (0.03,0.0,0.4), (0.0,0.3,0.3), (0.047,0.2,0.2), (0.02,0.1,0.3)]:
        r = minimize(obj, x0, method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-11, maxiter=300))
        print("start", x0, "->", np.round(r.x,6), r.fun, flush=True)
        if best is None or r.fun < best.fun: best = r
    print("BEST", best.x, best.fun)
    mA,nB,w = best.x
    print("sup full grid:", supE(mA,nB,w))