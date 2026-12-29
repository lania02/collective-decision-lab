import os as _os
_ROOT = _os.path.dirname(_os.path.abspath(__file__))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Cutting-plane LP over the symmetric static 2-audit strategy family.

Strategy family (symmetric):
  design: uniformly random unordered pair {i,j} among the 3 divergence classes.
  rule for pair {i,j}, k the third class:
    (1,0): a*J_i + b*J_j + c*J_k + d*MAJ      ((0,1) mirrored by symmetry)
    (1,1): e*0.5*(J_i+J_j) + f*J_k + g*MAJ
    (0,0): 0.5*y*(J_i+J_j) + p*J_k + q*MAJ
  a+b+c+d=1, e+f+g=1, y+p+q=1.
"""
import numpy as np
from scipy.optimize import linprog, minimize

C = 0.2
PAIRS = [(0,1,2),(0,2,1),(1,2,0)]

def acc_vec(r):
    r1,r2,r3 = r[:,0],r[:,1],r[:,2]
    return np.stack([1-C*(r1+r2+r3), 1-C+C*(r1-r2-r3), 1-C+C*(r2-r1-r3), 1-C+C*(r3-r1-r2)], axis=1)

def E_vec(r, x):
    a,b,cc,d,e,f,g,y,p,q = x
    A = acc_vec(r); reg = A.max(axis=1, keepdims=True) - A
    tot = np.zeros(len(r))
    for (i,j,k) in PAIRS:
        xi, xj = r[:,i], r[:,j]
        p00=(1-xi)*(1-xj); p01=(1-xi)*xj; p10=xi*(1-xj); p11=xi*xj
        A10 = a*reg[:,1+i]+b*reg[:,1+j]+cc*reg[:,1+k]+d*reg[:,0]
        A01 = a*reg[:,1+j]+b*reg[:,1+i]+cc*reg[:,1+k]+d*reg[:,0]
        A11 = e*0.5*(reg[:,1+i]+reg[:,1+j]) + f*reg[:,1+k] + g*reg[:,0]
        A00 = 0.5*y*(reg[:,1+i]+reg[:,1+j]) + p*reg[:,1+k] + q*reg[:,0]
        tot += p10*A10 + p01*A01 + p11*A11 + p00*A00
    return tot/3

def coeff_matrix(W):
    M = np.zeros((len(W), 10))
    for t in range(10):
        x = np.zeros(10); x[t] = 1.0
        M[:, t] = E_vec(W, x)
    return M

def chamber_grid(N):
    g = np.linspace(0, 1, N)
    r1,r2,r3 = np.meshgrid(g,g,g,indexing='ij')
    r1=r1.ravel(); r2=r2.ravel(); r3=r3.ravel()
    m = (r1>=r2-1e-12)&(r2>=r3-1e-12)&(r1+r2-r3<=1+1e-12)
    return np.stack([r1[m], r2[m], r3[m]], axis=1)

def solve_lp(W, M=None):
    if M is None: M = coeff_matrix(W)
    n = len(M); nvar = 11
    cobj = np.zeros(nvar); cobj[-1] = 1
    Aub = np.hstack([M, -np.ones((n,1))])
    bub = np.zeros(n)
    Aeq = np.zeros((3, nvar)); beq = np.ones(3)
    Aeq[0, [0,1,2,3]] = 1; Aeq[1, [4,5,6]] = 1; Aeq[2, [7,8,9]] = 1
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0,None)]*nvar, method='highs')
    return res

def sup_of(x, GRID):
    v = E_vec(GRID, x)
    idx = v.argmax()
    best = v[idx]; bestpt = GRID[idx]
    cons = [{'type':'ineq','fun': lambda r: 0.8+0.2*(r[2]-r[0]-r[1])-0.6},
            {'type':'ineq','fun': lambda r: r[0]-r[1]},
            {'type':'ineq','fun': lambda r: r[1]-r[2]}]
    for s in np.argsort(-v)[:25]:
        x0 = GRID[s]
        try:
            res = minimize(lambda r: -E_vec(r.reshape(1,3), x)[0], x0, method='SLSQP',
                           bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
        except Exception:
            continue
        if -res.fun > best:
            best = -res.fun; bestpt = res.x
    return best, bestpt

if __name__ == '__main__':
    GRID = chamber_grid(110)
    print("grid pts", len(GRID))
    # initial world set: coarse grid
    W0 = chamber_grid(25)
    W = W0.copy()
    x = None
    for it in range(40):
        res = solve_lp(W)
        t_lp = res.fun; x = res.x[:10]
        s, pt = sup_of(x, GRID)
        print(f"iter {it}: LP t={t_lp:.9f}  sup={s:.9f}  gap={s-t_lp:.2e}  pt={np.round(pt,5)}  nW={len(W)}")
        if s - t_lp < 1e-10:
            break
        W = np.vstack([W, pt.reshape(1,3)])
    print("x =", repr(x))
    print("value =", repr(s), " t_lp =", repr(t_lp))
    np.save(_os.path.join(_ROOT, "cutplane_x.npy"), x)
    np.save(_os.path.join(_ROOT, "cutplane_W.npy"), W)