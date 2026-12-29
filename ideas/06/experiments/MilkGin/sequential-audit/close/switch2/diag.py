import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Diagnostics: solve static/seq cutting-plane LP at given kappa, extract dual
worlds/weights, compute exact Fraction lower bounds (static enumeration, seq
backward induction). Usage: python diag.py 1.6 1.625 ...
"""
import numpy as np, sys, os, json
from fractions import Fraction as F
from scipy.optimize import linprog

BASE = _ROOT
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "seq"))
sys.path.insert(0, os.path.join(BASE, "static"))
import cutplane_static as cs
import cutplane_seq as cp
import certify_static as cstat
import certify_seq as cseq

C = 0.2
HERE = os.path.dirname(os.path.abspath(__file__))


def dmat(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 + r1 - r2 + r3,
                     1 + r1 + r2 - r3], axis=1)


def grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    d = dmat(R)
    return R[d[:, 1:].max(1) <= kappa + 1e-10]


def _dk(r):
    return [1 - r[0] + r[1] + r[2], 1 - r[1] + r[0] + r[2], 1 - r[2] + r[0] + r[1]]


def _cons(kappa):
    return [{'type': 'ineq', 'fun': (lambda kk:
            (lambda r: kk - max(_dk(r))))(kappa)}]


from scipy.optimize import minimize


def sup_static(x, G, kappa, ntop=10):
    v = cs.E_vec(G, x); best = v.max()
    for si in np.argsort(-v)[:ntop]:
        try:
            r2 = minimize(lambda r: -cs.E_vec(r.reshape(1, 3), x)[0], G[si],
                          method='SLSQP', bounds=[(0, 1)] * 3,
                          constraints=_cons(kappa),
                          options=dict(ftol=1e-15, maxiter=200))
            if r2.success: best = max(best, -r2.fun)
        except Exception:
            pass
    return best


def sup_seq(z, G, kappa, ntop=10):
    v = cp.batch_E(z, G); best = v.max()
    for si in np.argsort(-v)[:ntop]:
        try:
            r2 = minimize(lambda r: -cp.batch_E(z, r.reshape(1, 3))[0], G[si],
                          method='SLSQP', bounds=[(0, 1)] * 3,
                          constraints=_cons(kappa),
                          options=dict(ftol=1e-15, maxiter=200))
            if r2.success: best = max(best, -r2.fun)
        except Exception:
            pass
    return best


def solve_static(kappa, iters=15):
    W = grid_k(25, kappa); G = grid_k(41, kappa); G2 = grid_k(51, kappa)
    res = None
    for it in range(iters):
        M = cs.coeff_matrix(W)
        res = cs.solve_lp(W, M)
        v, x = res.fun, res.x[:10]
        s = max(sup_static(x, G, kappa), sup_static(x, G2, kappa, 6))
        if s - v < 2e-7:
            break
        W = np.vstack([W, G[np.argmax(cs.E_vec(G, x))]])
    lam = -np.asarray(res.ineqlin.marginals)
    return res.fun / C, s / C, x, W, lam


def solve_seq(kappa, iters=15):
    W = grid_k(25, kappa); G = grid_k(41, kappa); G2 = grid_k(51, kappa)
    res = None
    for it in range(iters):
        rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
        for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        v, z = res.fun, res.x
        s = max(sup_seq(z, G, kappa), sup_seq(z, G2, kappa, 6))
        if s - v < 2e-7:
            break
        W = np.vstack([W, G[np.argmax(cp.batch_E(z, G))]])
    lam = -np.asarray(res.ineqlin.marginals)
    return res.fun / C, s / C, z, W, lam


def dual_worlds(W, lam, thr=1e-6):
    keep = lam > thr
    idx = np.where(keep)[0]
    w = lam[idx] / lam[idx].sum()
    return [list(map(float, W[i])) for i in idx], list(map(float, w))


def exact_lower_static(worlds, weights):
    Wf = [[F(str(x)) for x in r] for r in worlds]
    wf = [F(str(x)) for x in weights]
    L, info = cstat.lower_bound_exact(Wf, wf)
    return L, info


def exact_lower_seq(worlds, weights):
    Wf = [[F(str(x)) for x in r] for r in worlds]
    wf = [F(str(x)) for x in weights]
    L, _, _ = cseq.backward_induction(Wf, wf)
    return L


if __name__ == "__main__":
    ks = sys.argv[1:] or ["1.6"]
    out = []
    for kraw in ks:
        k = float(kraw) if '/' not in kraw else eval(kraw)
        ls, ss, x, Ws, lams = solve_static(k)
        lq, sq, z, Wq, lamq = solve_seq(k)
        sw, swt = dual_worlds(Ws, lams)
        qw, qwt = dual_worlds(Wq, lamq)
        Ls, info_s = exact_lower_static(sw, swt)
        Lq = exact_lower_seq(qw, qwt)
        rec = dict(kappa=k, Fs_lp=ls, Fs_sup=ss, Fq_lp=lq, Fq_sup=sq,
                   Ls=float(Ls) / C, Lq=float(Lq) / C,
                   gap_lp=ls - lq, gap_bounds=float(Ls) / C - sq,
                   static_dual=list(zip(sw, swt)),
                   seq_dual=list(zip(qw, qwt)),
                   x=list(map(float, x)))
        out.append(rec)
        print(f"k={k:.4f} Fs∈[{ls:.5f},{ss:.5f}] Fq∈[{lq:.5f},{sq:.5f}] "
              f"Ls={float(Ls)/C:.5f} Lq={float(Lq)/C:.5f} "
              f"gap≥{float(Ls)/C - sq:.5f} nSD={len(sw)} nQD={len(qw)}", flush=True)
        print("  static dual:", [(np.round(w, 4), np.round(r, 4)) for w, r in
              zip(swt, sw)], flush=True)
        print("  seq dual:", [(np.round(w, 4), np.round(r, 4)) for w, r in
              zip(qwt, qw)], flush=True)
    json.dump(out, open(os.path.join(HERE, "diag_results.json"), "w"), indent=1,
              default=float)
