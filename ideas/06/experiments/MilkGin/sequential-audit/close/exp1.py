# -*- coding: utf-8 -*-
"""Explore sup_r E_{m,n}(r) for the symmetric sequential strategy (float)."""
import numpy as np
from scipy.optimize import minimize

C = 0.2

def chambers(r):
    """return argmax index (0=MAJ,1..3=Ji) by max d -> min d"""
    d = np.stack([r[:,0]+r[:,1]+r[:,2],
                  1 - r[:,0] + r[:,1] + r[:,2],
                  1 + r[:,0] - r[:,1] + r[:,2],
                  1 + r[:,0] + r[:,1] - r[:,2]], axis=1)
    return d.min(axis=1, keepdims=True)

def E_batch(r, m, n):
    r = np.atleast_2d(r)
    d = np.stack([r[:,0]+r[:,1]+r[:,2],
                  1 - r[:,0] + r[:,1] + r[:,2],
                  1 + r[:,0] - r[:,1] + r[:,2],
                  1 + r[:,0] + r[:,1] - r[:,2]], axis=1)
    R = C*(d - d.min(axis=1, keepdims=True))       # (N,4)
    tot = np.zeros(len(r))
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        xi, xj, xl = r[:, i], r[:, j], r[:, l]
        Ri, Rj, Rl, R0 = R[:, i+1], R[:, j+1], R[:, l+1], R[:, 0]
        b1 = xi*(xi*Ri + (1-xi)*(m*R0 + (1-m)/2*(Rj+Rl)))
        bj = xj*Rj + (1-xj)*(n*R0 + (1-n)*Rl)
        bl = xl*Rl + (1-xl)*(n*R0 + (1-n)*Rj)
        tot += b1 + (1-xi)*0.5*(bj+bl)
    return tot/3

def inD(r):
    r = np.atleast_2d(r)
    return (np.minimum.reduce([r[:,0]-r[:,1]-r[:,2], r[:,1]-r[:,0]-r[:,2], r[:,2]-r[:,0]-r[:,1]]) >= -1-1e-12).all(axis=1) if False else None

def feasible(r):
    r1,r2,r3 = r
    return min(r1-r2-r3, r2-r1-r3, r3-r1-r2) >= -1

def grid(N):
    g = np.linspace(0,1,N)
    X = np.stack(np.meshgrid(g,g,g,indexing='ij'),axis=-1).reshape(-1,3)
    ok = np.minimum.reduce([X[:,0]-X[:,1]-X[:,2], X[:,1]-X[:,0]-X[:,2], X[:,2]-X[:,0]-X[:,1]]) >= -1-1e-12
    return X[ok]

def supE(m, n, N=41, seed=0):
    G = grid(N)
    v = E_batch(G, m, n)
    best = v.max()
    cons = [{'type':'ineq','fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0}]
    top = np.argsort(-v)[:25]
    pts = []
    for si in top:
        r2 = minimize(lambda r: -E_batch(r, m, n)[0], G[si], method='SLSQP',
                      bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-16, maxiter=400))
        if -r2.fun > best - 1e-12:
            pts.append((-r2.fun, r2.x))
            if -r2.fun > best: best = -r2.fun
    pts.sort(key=lambda t: -t[0])
    return best, pts[:6]

if __name__ == "__main__":
    for (m,n) in [(1/27, 3/5), (0.03,0.6), (0.0,0.6), (0.037,0.6), (1/27,0.55),(1/27,0.65)]:
        b, pts = supE(m,n)
        print(f"m={m:.4f} n={n:.4f} sup={b:.9f}", "argmax:", [(round(float(p[0]),9), np.round(p[1],5).tolist()) for p in pts[:3]])