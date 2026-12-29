# -*- coding: utf-8 -*-
"""lead_check v2：全混合静态策略（960 纯策略凸包）切平面 LP，最坏世界搜索含 kink（chamber 边界）与可行域面。

关键修正：E_mix 在 chamber 边界 r_i=r_j 与可行域面 d_i=1+h 上有 kink 最大值，
单靠网格+SLSQP 会漏（R8 首版误得 F_s(1.67)=0.3123，实际该 plan 在 (t,h,t) 上 ≥0.3215）。
本脚本的 worst_world 用：细网格 + 面 d_i=1+h 的 2D 网格 + 线 (h,t,t)/(t,h,t)/(t,t,h)/(t,t,t) + SLSQP。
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
    r = np.atleast_2d(r)
    R = regF(r)
    tot = np.zeros(len(r))
    for dg in DESIGNS:
        Pr = outprobs(r, dg)
        tot += np.einsum("no,oa,na->n", Pr, A[dg], R)
    return tot


def candidate_worlds(h, ngrid=25, nface=41, nline=161):
    """候选世界：网格 + 面 d_i=1+h 2D 网格 + 线 (h,t,t) 等 + 对角。"""
    pts = []
    g = np.linspace(0, 1, ngrid)
    G = np.stack(np.meshgrid(g, g, g, indexing="ij"), axis=-1).reshape(-1, 3)
    dm = np.maximum.reduce([G[:, 0] + G[:, 1] + G[:, 2],
                            1 - G[:, 0] + G[:, 1] + G[:, 2],
                            1 - G[:, 1] + G[:, 0] + G[:, 2],
                            1 - G[:, 2] + G[:, 0] + G[:, 1]])
    pts.append(G[dm <= 1 + h + 1e-12])
    # 面 d_i = 1+h：r_j + r_l - r_i = h  -> r_i = r_j + r_l - h
    gf = np.linspace(0, 1, nface)
    A2, B2 = np.meshgrid(gf, gf)
    a = A2.ravel(); b = B2.ravel()
    for i in range(3):
        j, l = [q for q in range(3) if q != i]
        ri = a + b - h
        ok = (ri >= 0) & (ri <= 1)
        P = np.zeros((ok.sum(), 3)); P[:, j] = a[ok]; P[:, l] = b[ok]; P[:, i] = ri[ok]
        pts.append(P)
    # 线与对角
    t = np.linspace(0, 1, nline)
    L = []
    for i in range(3):
        j, l = [q for q in range(3) if q != i]
        P = np.zeros((nline, 3)); P[:, i] = h; P[:, j] = t; P[:, l] = t
        L.append(P)
    P = np.stack([t, t, t], axis=1)
    L.append(P)
    pts.append(np.vstack(L))
    W = np.vstack(pts)
    dm = np.maximum.reduce([W[:, 0] + W[:, 1] + W[:, 2],
                            1 - W[:, 0] + W[:, 1] + W[:, 2],
                            1 - W[:, 1] + W[:, 0] + W[:, 2],
                            1 - W[:, 2] + W[:, 0] + W[:, 1]])
    W = W[(dm <= 1 + h + 1e-10) & np.all(W >= -1e-12) & np.all(W <= 1 + 1e-12)]
    W = np.unique(np.round(W, 12), axis=0)
    return W


def worst_world(A, h, cand, n_top=15):
    v = E_mix(cand, A)
    best = v.max(); pt = cand[v.argmax()]
    cons = [{"type": "ineq", "fun": lambda r: [h - (r[1] + r[2] - r[0]), h - (r[0] + r[2] - r[1]), h - (r[0] + r[1] - r[2])]}]
    for s in np.argsort(-v)[:n_top]:
        try:
            res = minimize(lambda r: -E_mix(r.reshape(1, 3), A)[0], cand[s], method="SLSQP",
                           bounds=[(0, 1)] * 3, constraints=cons, options=dict(ftol=1e-15, maxiter=300))
            if res.success and -res.fun > best:
                best = -res.fun; pt = res.x
        except Exception:
            pass
    return best, pt


def solve(kappa, iters=30, verbose=True):
    h = float(kappa) - 1
    cand = candidate_worlds(h)
    W = cand[np.argsort(-np.abs(cand).sum(1))[:0]] if False else np.vstack([cand, ])
    last = None
    for it in range(iters):
        M = E_matrix(W).T
        nw, ns = M.shape
        cobj = np.zeros(ns + 1); cobj[-1] = 1.0
        A_ub = np.hstack([M, -np.ones((nw, 1))])
        b_ub = np.zeros(nw)
        A_eq = np.zeros((1, ns + 1)); A_eq[0, :ns] = 1.0
        res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        x = res.x[:ns]; t = res.x[-1]
        A = tables(x)
        wval, wpt = worst_world(A, h, cand)
        if verbose:
            print(f"  it{it}: LP t={t:.8f} worst={wval:.8f} gap={wval-t:.2e} nW={nw}", flush=True)
        if last is not None and wval - t < 1e-10:
            break
        last = (t, wval)
        # 只在最坏世界不在 W 时加入
        if np.min(np.abs(W - wpt).max(axis=1)) > 1e-9:
            W = np.vstack([W, wpt.reshape(1, 3)])
    return dict(kappa=float(kappa), h=h, Fs_low=t, Fs_est=wval, x=[float(z) for z in x],
                worst_pt=wpt.tolist(), nW=len(W))


if __name__ == "__main__":
    import json
    out = {}
    for k in [1.6666667, 1.67, 1.675, 1.68, 1.70]:
        r = solve(k)
        h = k - 1; psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81
        print(f"kappa={k}: F_s in [{r['Fs_low']:.8f}, {r['Fs_est']:.8f}] psi={psi:.8f} diff_est={r['Fs_est']-psi:+.2e}")
        out[str(k)] = r
    json.dump(out, open(os.path.join(os.path.dirname(__file__), "probe_full2.json"), "w"))