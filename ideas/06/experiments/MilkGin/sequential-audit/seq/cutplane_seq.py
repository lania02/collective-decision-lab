import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Cutting-plane LP for the sequential 2-audit minimax value (float, to locate optimum)."""
import numpy as np, itertools
from scipy.optimize import linprog, minimize

C = 0.2

def acc_vec(r):
    r1,r2,r3 = r[:,0],r[:,1],r[:,2]
    return np.stack([1-C*(r1+r2+r3), 1-C+C*(r1-r2-r3), 1-C+C*(r2-r1-r3), 1-C+C*(r3-r1-r2)], axis=1)

def reg_vec(r):
    a = acc_vec(r)
    return a.max(axis=1, keepdims=True) - a

N1, N2, N3 = 3, 18, 144   # z1, z2, z3 (incl. action)
NV = 1 + N1 + N2 + N3 + 1  # + v

def idx1(c1): return 1 + c1
def idx2(c1,x1,c2): return 1 + N1 + ((c1*2+x1)*3 + c2)
def idx3(c1,x1,c2,x2,a): return 1 + N1 + N2 + ((((c1*2+x1)*3 + c2)*2 + x2)*4 + a)
VIDX = NV - 1

def build_eq():
    rows=[]; b=[]
    row = np.zeros(NV)
    for c1 in range(3): row[idx1(c1)] = 1
    rows.append(row); b.append(1.0)
    for c1 in range(3):
        for x1 in range(2):
            row = np.zeros(NV); row[idx1(c1)] = -1
            for c2 in range(3): row[idx2(c1,x1,c2)] += 1
            rows.append(row); b.append(0.0)
            for c2 in range(3):
                for x2 in range(2):
                    row = np.zeros(NV); row[idx2(c1,x1,c2)] = -1
                    for a in range(4): row[idx3(c1,x1,c2,x2,a)] += 1
                    rows.append(row); b.append(0.0)
    return np.array(rows), np.array(b)

AEQ, BEQ = build_eq()

def world_row(r, reg):
    """row vector such that row @ z = E(r)"""
    row = np.zeros(NV)
    p = [1-r[0], r[0]], [1-r[1], r[1]], [1-r[2], r[2]]
    for c1 in range(3):
        for x1 in range(2):
            for c2 in range(3):
                for x2 in range(2):
                    pr = p[c1][x1]*p[c2][x2]
                    for a in range(4):
                        row[idx3(c1,x1,c2,x2,a)] = pr*reg[a]
    row[VIDX] = -1.0
    return row

def E_of_z(z, r):
    return -(world_row(r, reg_of_one(r))[:-1] @ z[:-1])

def reg_of_one(r):
    a = acc_vec(np.array([r]))[0]
    return a.max() - a

def grid_all(N):
    g = np.linspace(0, 1, N)
    r1,r2,r3 = np.meshgrid(g,g,g,indexing='ij')
    r1=r1.ravel(); r2=r2.ravel(); r3=r3.ravel()
    R = np.stack([r1,r2,r3], axis=1)
    ok = acc_vec(R)[:,1:].min(axis=1) >= 0.6-1e-12
    return R[ok]

def chamber_grid(N):
    g = np.linspace(0, 1, N)
    r1,r2,r3 = np.meshgrid(g,g,g,indexing='ij')
    r1=r1.ravel(); r2=r2.ravel(); r3=r3.ravel()
    m = (r1>=r2-1e-12)&(r2>=r3-1e-12)&(r1+r2-r3<=1+1e-12)
    return np.stack([r1[m], r2[m], r3[m]], axis=1)

def batch_E(z, W):
    """E(z) for all worlds in W via matrix product with regret rows"""
    reg = reg_vec(W)   # (n,4)
    p = np.stack([1-W[:,0], W[:,0]], axis=1)
    p = np.stack([np.stack([1-W[:,0], W[:,0]],axis=1),
                  np.stack([1-W[:,1], W[:,1]],axis=1),
                  np.stack([1-W[:,2], W[:,2]],axis=1)], axis=1)  # (n,3,2)
    Z3 = z[1+N1+N2:1+N1+N2+N3].reshape(3,2,3,2,4)
    out = np.zeros(len(W))
    for c1 in range(3):
        for x1 in range(2):
            for c2 in range(3):
                for x2 in range(2):
                    pr = p[:,c1,x1]*p[:,c2,x2]
                    out += pr * (reg @ Z3[c1,x1,c2,x2])
    return out/1.0

if __name__ == '__main__':
    W = grid_all(11)
    print("init W", len(W))
    GRID = grid_all(60)
    print("eval grid", len(GRID))
    for it in range(60):
        rows = np.zeros((len(W), NV))
        reg = reg_vec(W)
        for i in range(len(W)): rows[i] = world_row(W[i], reg[i])
        cobj = np.zeros(NV); cobj[VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=AEQ, b_eq=BEQ,
                      bounds=[(0,None)]*NV, method='highs')
        z = res.x; t = res.fun
        vals = batch_E(z, GRID)
        idx = vals.argmax(); s = vals[idx]; pt = GRID[idx]
        cons = [{'type':'ineq','fun': lambda r: 0.8+0.2*(min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]))-0.6}]
        for si in np.argsort(-vals)[:15]:
            try:
                res2 = minimize(lambda r: -batch_E(z, r.reshape(1,3))[0], GRID[si], method='SLSQP',
                                bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
            except Exception:
                continue
            if -res2.fun > s + 1e-15:
                s = -res2.fun; pt = res2.x
        print(f"iter {it}: LP={t:.9f} grid_sup={s:.9f} gap={s-t:.2e} pt={np.round(pt,4)} W={len(W)}")
        if s - t < 1e-11: break
        W = np.vstack([W, pt.reshape(1,3)])
    np.save(_os.path.join(_ROOT, "seq", "cutplane_z.npy"), z)
    np.save(_os.path.join(_ROOT, "seq", "cutplane_W.npy"), W)
    print("value", t)


