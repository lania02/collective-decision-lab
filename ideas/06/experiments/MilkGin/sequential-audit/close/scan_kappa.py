import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Scan F_s(kappa), F_q(kappa) (d-units, c=0.2) over kappa via cutting-plane LP (float)."""
import numpy as np, sys, time, json
from scipy.optimize import linprog, minimize
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
sys.path.insert(0, _ROOT)
import cutplane_seq as cp
import cutplane_static as cs

C = 0.2

def dmat(R):
    r1, r2, r3 = R[:,0], R[:,1], R[:,2]
    return np.stack([r1+r2+r3, 1-r1+r2+r3, 1+r1-r2+r3, 1+r1+r2-r3], axis=1)

def grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    r1, r2, r3 = np.meshgrid(g, g, g, indexing='ij')
    R = np.stack([r1.ravel(), r2.ravel(), r3.ravel()], axis=1)
    d = dmat(R)
    ok = d.min(axis=1) >= -1e-13   # always
    ok &= d[:, 1:].max(axis=1) <= kappa + 1e-12
    return R[ok]

def chamber_grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    r1, r2, r3 = np.meshgrid(g, g, g, indexing='ij')
    r1 = r1.ravel(); r2 = r2.ravel(); r3 = r3.ravel()
    m = (r1 >= r2-1e-12) & (r2 >= r3-1e-12) & (r1+r2-r3 <= kappa-1+1e-12)
    return np.stack([r1[m], r2[m], r3[m]], axis=1)

def cons_k(kappa):
    return [{'type':'ineq', 'fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0 - kappa}]

def sup_seq(z, GRID, kappa):
    v = cp.batch_E(z, GRID)
    best = v.max()
    for si in np.argsort(-v)[:15]:
        try:
            r2 = minimize(lambda r: -cp.batch_E(z, r.reshape(1,3))[0], GRID[si], method='SLSQP',
                          bounds=[(0,1)]*3, constraints=cons_k(kappa), options=dict(ftol=1e-15, maxiter=300))
            if -r2.fun > best: best = -r2.fun
        except Exception: pass
    return best

def sup_static(x, GRID, kappa):
    v = cs.E_vec(GRID, x)
    best = v.max()
    cons = cons_k(kappa) + [{'type':'ineq','fun': lambda r: r[0]-r[1]}, {'type':'ineq','fun': lambda r: r[1]-r[2]}]
    for si in np.argsort(-v)[:15]:
        try:
            r2 = minimize(lambda r: -cs.E_vec(r.reshape(1,3), x)[0], GRID[si], method='SLSQP',
                          bounds=[(0,1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=300))
            if -r2.fun > best: best = -r2.fun
        except Exception: pass
    return best

def solve_seq(kappa, N=55, NW=22, iters=30, tol=1e-11):
    GRID = grid_k(N, kappa)
    W = grid_k(NW, kappa)
    z = None; t = None
    for it in range(iters):
        rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
        for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
                      bounds=[(0,None)]*cp.NV, method='highs')
        z = res.x; t = res.fun
        s = sup_seq(z, GRID, kappa)
        if s - t < tol: break
        idx = np.argmax(cp.batch_E(z, GRID))
        W = np.vstack([W, GRID[idx].reshape(1,3)])
    return t, s, z

def solve_static(kappa, N=70, NW=22, iters=30, tol=1e-11):
    GRID = chamber_grid_k(N, kappa)
    W = chamber_grid_k(NW, kappa)
    x = None; t = None
    for it in range(iters):
        M = cs.coeff_matrix(W)
        res = cs.solve_lp(W, M)
        t = res.fun; x = res.x[:10]
        s = sup_static(x, GRID, kappa)
        if s - t < tol: break
        v = cs.E_vec(GRID, x)
        W = np.vstack([W, GRID[np.argmax(v)].reshape(1,3)])
    return t, s, x

if __name__ == "__main__":
    ks = [float(a) for a in sys.argv[1:]] if len(sys.argv) > 1 else [1.50,1.52,1.54,1.56,1.58,1.60,1.62,1.64,1.66,1.68,1.70,1.75,1.80,2.0]
    out = []
    for k in ks:
        t0=time.time()
        ts, ss, x = solve_static(k)
        tq, sq, z = solve_seq(k)
        Fs = ss/C; Fq = sq/C
        out.append(dict(kappa=k, Fs=Fs, Fq=Fq, gap=Fs-Fq, plat=Fs-(2*k-3)))
        print(f"kappa={k:.3f} Fs={Fs:.8f} Fq={Fq:.8f} gap={Fs-Fq:.3e} Fs-(2k-3)={Fs-(2*k-3):+.3e} ({time.time()-t0:.1f}s)", flush=True)
    json.dump(out, open(_os.path.join(_ROOT, "close", "scan_kappa.json"),"w"), indent=1)