import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Reliable F_s(kappa), F_q(kappa) probe in D(kappa), d-units / c.

Static: symmetric 10-param family (cutplane_static), cutting-plane LP.
Seq:    165-var behavior strategy (cutplane_seq), cutting-plane LP.
Sup: fine grid (two resolutions) + multi-start SLSQP with D(kappa) constraints.
Only numpy+scipy; writes results to switch2/probe_results.json.
"""
import numpy as np, sys, os, json, time
from scipy.optimize import linprog, minimize

BASE = _ROOT
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "seq"))
import cutplane_static as cs
import cutplane_seq as cp

C = 0.2
HERE = os.path.dirname(os.path.abspath(__file__))


def dmat(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 + r1 - r2 + r3,
                     1 + r1 + r2 - r3], axis=1)


def feas(R, kappa, tol=1e-10):
    d = dmat(R)
    return d[:, 1:].max(axis=1) <= kappa + tol


def grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    return R[feas(R, kappa)]


def _dk(r):
    return [1 - r[0] + r[1] + r[2], 1 - r[1] + r[0] + r[2], 1 - r[2] + r[0] + r[1]]


def _cons(kappa):
    return [{'type': 'ineq', 'fun': (lambda kk:
            (lambda r: kk - max(_dk(r))))(kappa)}]


def sup_static(x, GRID, kappa, ntop=10):
    v = cs.E_vec(GRID, x)
    best = v.max(); bestpt = GRID[v.argmax()]
    for si in np.argsort(-v)[:ntop]:
        try:
            r2 = minimize(lambda r: -cs.E_vec(r.reshape(1, 3), x)[0], GRID[si],
                          method='SLSQP', bounds=[(0, 1)] * 3,
                          constraints=_cons(kappa),
                          options=dict(ftol=1e-15, maxiter=300))
            if r2.success and -r2.fun > best:
                best = -r2.fun; bestpt = r2.x
        except Exception:
            pass
    return best, bestpt


def sup_seq(z, GRID, kappa, ntop=10):
    v = cp.batch_E(z, GRID)
    best = v.max(); bestpt = GRID[v.argmax()]
    for si in np.argsort(-v)[:ntop]:
        try:
            r2 = minimize(lambda r: -cp.batch_E(z, r.reshape(1, 3))[0], GRID[si],
                          method='SLSQP', bounds=[(0, 1)] * 3,
                          constraints=_cons(kappa),
                          options=dict(ftol=1e-15, maxiter=300))
            if r2.success and -r2.fun > best:
                best = -r2.fun; bestpt = r2.x
        except Exception:
            pass
    return best, bestpt


def solve_static(kappa, iters=25, NW=25, NF=41):
    W = grid_k(NW, kappa)
    GRID = grid_k(NF, kappa)
    GRID2 = grid_k(51, kappa)
    x = None; v = None
    for it in range(iters):
        M = cs.coeff_matrix(W)
        res = cs.solve_lp(W, M)
        v = res.fun; x = res.x[:10]
        s, pt = sup_static(x, GRID, kappa)
        s2, _ = sup_static(x, GRID2, kappa, ntop=6)
        print(f"  st it{it} v={v:.5f} s={s:.5f} s2={s2:.5f} nW={len(W)}", flush=True)
        if max(s, s2) - v < 1e-9:
            break
        W = np.vstack([W, pt.reshape(1, 3)])
    s, pt = sup_static(x, GRID2, kappa, ntop=12)
    return v / C, s / C, x, pt, len(W)


def solve_seq(kappa, iters=25, NW=25, NF=41):
    W = grid_k(NW, kappa)
    GRID = grid_k(NF, kappa)
    GRID2 = grid_k(51, kappa)
    z = None; v = None
    for it in range(iters):
        rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
        for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        v = res.fun; z = res.x
        s, pt = sup_seq(z, GRID, kappa)
        s2, _ = sup_seq(z, GRID2, kappa, ntop=6)
        print(f"  sq it{it} v={v:.5f} s={s:.5f} s2={s2:.5f} nW={len(W)}", flush=True)
        if max(s, s2) - v < 1e-9:
            break
        W = np.vstack([W, pt.reshape(1, 3)])
    s, pt = sup_seq(z, GRID2, kappa, ntop=12)
    return v / C, s / C, z, pt, len(W)


def always_maj(kappa):
    # sup regret of constant MAJ over D(kappa): max 2 r1 - 1
    g = np.linspace(0, 1, 121)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    R = R[feas(R, kappa)]
    return float((2 * R[:, 0] - 1).max()) / C


def _parse(s):
    if '/' in s:
        a, b = s.split('/'); return float(a) / float(b)
    return float(s)


if __name__ == "__main__":
    ks = [_parse(a) for a in sys.argv[1:]] or [1.55, 1.6, 5/3, 1.7, 1.75, 1.8, 1.9]
    out = []
    for k in ks:
        t0 = time.time()
        ls, ss, x, pt, nw = solve_static(k)
        lq, sq, z, ptq, nwq = solve_seq(k)
        maj = always_maj(k)
        rec = dict(kappa=k, Fs_lp=ls, Fs_sup=ss, Fq_lp=lq, Fq_sup=sq,
                   gap_sup=ss - sq, gap_lp=ls - lq,
                   plat_s=ss - (2*k - 3), plat_q=sq - (2*k - 3),
                   F_maj=maj, pt_s=list(map(float, pt)), pt_q=list(map(float, ptq)),
                   nW=nw, dt=time.time() - t0)
        out.append(rec)
        print(f"k={k:.4f} Fs={ss:.6f}(lp {ls:.6f}) Fq={sq:.6f}(lp {lq:.6f}) "
              f"gap={ss-sq:.3e} plat_s={rec['plat_s']:+.3f} maj={maj:.4f} "
              f"({rec['dt']:.1f}s)", flush=True)
    json.dump(out, open(os.path.join(HERE, "probe_results.json"), "w"), indent=1)
