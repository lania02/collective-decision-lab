# -*- coding: utf-8 -*-
"""lead_check：全混合静态策略（960 纯静态策略的凸包）的数值 F_s 上界（切平面 LP + SLSQP 最坏世界）。

目的：核验 R6 的切平面 LP（限制在 10 参数对称族、不含对角设计）是否低估 F_s；
给出 κ∈[1.65,1.70] 的数值 F_s 并判断真实交叉点位置。
"""
import os, sys, itertools
import numpy as np
from scipy.optimize import linprog, minimize

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
STRATS = []
for dg in DESIGNS:
    n_out = 3 if dg[0] == dg[1] else 4
    for rule in itertools.product(range(4), repeat=n_out):
        STRATS.append((dg, rule))


def regF(r):
    """F 单位悔损向量 (4,)，r: (n,3) -> (n,4)。"""
    r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
    d = np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2], axis=1)
    return d - d.min(axis=1, keepdims=True)


def outprobs(r, dg):
    k, l = dg
    if k == l:
        ri = r[:, k]
        return np.stack([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2], axis=1)
    ri, rj = r[:, k], r[:, l]
    return np.stack([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj], axis=1)


def E_matrix(r):
    """(n_strat, n_world) F 单位。"""
    n = len(r)
    R = regF(r)
    rows = []
    for dg, rule in STRATS:
        Pr = outprobs(r, dg)
        e = np.zeros(n)
        for o in range(Pr.shape[1]):
            e += Pr[:, o] * R[:, rule[o]]
        rows.append(e)
    return np.array(rows)


def tables(x):
    """混合策略 x (960,) -> A[dg_idx][o][a] 概率表。"""
    A = {}
    idx = 0
    for dg in DESIGNS:
        n_out = 3 if dg[0] == dg[1] else 4
        arr = np.zeros((n_out, 4))
        for _ in range(4 ** n_out):
            rule = STRATS[idx][1]
            for o in range(n_out):
                arr[o, rule[o]] += x[idx]
            idx += 1
        A[dg] = arr
    return A


def E_mix(r, A):
    """混合策略在 r (n,3) 上的期望悔损 (n,)（F 单位）。"""
    r = np.atleast_2d(r)
    R = regF(r)
    tot = np.zeros(len(r))
    for dg in DESIGNS:
        Pr = outprobs(r, dg)
        arr = A[dg]                      # (n_out, 4)
        tot += np.einsum("no,oa,na->n", Pr, arr, R)
    return tot


def worst_world(A, h, grid, n_top=12):
    """在 D(1+h) 上最大化 E_mix（网格 + SLSQP）。"""
    v = E_mix(grid, A)
    best = v.max(); pt = grid[v.argmax()]
    cons = [{"type": "ineq", "fun": lambda r: [h - (r[1] + r[2] - r[0]), h - (r[0] + r[2] - r[1]), h - (r[0] + r[1] - r[2])]}]
    for s in np.argsort(-v)[:n_top]:
        try:
            res = minimize(lambda r: -E_mix(r.reshape(1, 3), A)[0], grid[s], method="SLSQP",
                           bounds=[(0, 1)] * 3, constraints=cons, options=dict(ftol=1e-15, maxiter=300))
            if res.success and -res.fun > best:
                best = -res.fun; pt = res.x
        except Exception:
            pass
    return best, pt


def solve(kappa, iters=25, verbose=True):
    h = float(kappa) - 1
    # 初始世界：D 上网格
    g = np.linspace(0, 1, 26)
    G = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    dmax = np.maximum.reduce([G.sum(1), 1 - G[:, 0] + G[:, 1] + G[:, 2], 1 - G[:, 1] + G[:, 0] + G[:, 2], 1 - G[:, 2] + G[:, 0] + G[:, 1]])
    G = G[dmax <= 1 + h + 1e-12]
    W = [r.reshape(1, 3) for r in G]
    worst_pts = []
    last = None
    for it in range(iters):
        Wm = np.vstack(W)
        M = E_matrix(Wm).T          # (nw, 960)
        nw, ns = M.shape
        cobj = np.zeros(ns + 1); cobj[-1] = 1.0
        A_ub = np.hstack([M, -np.ones((nw, 1))])
        b_ub = np.zeros(nw)
        A_eq = np.zeros((1, ns + 1)); A_eq[0, :ns] = 1.0
        res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        x = res.x[:ns]; t = res.x[-1]
        A = tables(x)
        wval, wpt = worst_world(A, h, G)
        if verbose:
            print(f"  it{it}: LP t={t:.8f} worst={wval:.8f} gap={wval-t:.2e} nW={nw}")
        worst_pts.append(wpt.tolist())
        W.append(wpt.reshape(1, 3))
        if last is not None and wval - t < 1e-10:
            break
        last = (t, wval)
    return dict(kappa=float(kappa), h=h, Fs_low=t, Fs_worst_est=wval, x=[float(z) for z in x],
                worst_pts=worst_pts)


if __name__ == "__main__":
    res = {}
    for k in [1.65, 1.67, 1.675, 1.68, 1.70]:
        r = solve(k)
        psi = 2 * r["h"] - 1 + r["h"] ** 2 * (1 - 2 * r["h"]) / 3 + 2 / 81
        print(f"kappa={k}: Fs≈{max(r['Fs_low'],0):.8f} (worst {r['Fs_worst_est']:.8f}) psi={psi:.8f} diff={r['Fs_worst_est']-psi:+.2e}")
        res[str(k)] = dict(Fs_low=r["Fs_low"], Fs_est=r["Fs_worst_est"], psi=psi)