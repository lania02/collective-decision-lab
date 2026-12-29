# -*- coding: utf-8 -*-
"""候选族快速 float 枚举 + 连续 max-min 优化（F 单位，numpy 向量化）。"""
import itertools
import numpy as np
from scipy.optimize import minimize

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
_R3 = np.array(list(itertools.product(range(4), repeat=3)))
_R4 = np.array(list(itertools.product(range(4), repeat=4)))
RULES = {d: (_R3 if d[0] == d[1] else _R4) for d in DESIGNS}


def regs_f(h, t, q0):
    a = 2 * h - 1
    b = 2 * h - 2 * t
    d = 1 - 2 * q0
    return np.array([
        [a, 0, b, b],
        [a, b, 0, b],
        [a, b, b, 0],
        [0, d, d, d],
    ], dtype=float)


def probs(worlds, d):
    k, l = d
    P = []
    for r in worlds:
        if k == l:
            ri = r[k]
            P.append([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2])
        else:
            ri, rj = r[k], r[l]
            P.append([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj])
    return np.array(P)


def all_E(h, t, q0, q):
    worlds = [[h, t, t], [t, h, t], [t, t, h], [q0, q0, q0]]
    w = np.array([(1 - q) / 3] * 3 + [q])
    R = regs_f(h, t, q0)
    rows, meta = [], []
    for d in DESIGNS:
        P = probs(worlds, d)          # 4 × n_out
        A = RULES[d]                  # n × n_out
        Reg = R[:, A]                 # 4 × n × n_out
        Ew = (P[:, None, :] * Reg).sum(axis=2)   # 4 × n
        rows.append(w @ Ew)
        for row in A:
            meta.append((d, tuple(int(x) for x in row)))
    return np.concatenate(rows), meta


def min_E(x, h):
    t, q0, q = x
    if t <= 0 or q0 <= 0 or q <= 0 or t >= h or q0 >= h or q >= 1:
        return 1e9
    E, _ = all_E(h, t, q0, q)
    return -E.min()


def optimize(h, starts=None):
    best = None
    if starts is None:
        starts = [(0.3, 0.1, 0.05), (0.27, 0.09, 0.01), (0.31, 0.07, 0.05), (0.35, 0.05, 0.1)]
    for s in starts:
        res = minimize(min_E, x0=np.array(s), args=(h,), method="Nelder-Mead",
                       options={"xatol": 1e-10, "fatol": 1e-10, "maxiter": 2000})
        if best is None or res.fun < best.fun:
            best = res
    t, q0, q = best.x
    E, meta = all_E(h, t, q0, q)
    act = [(meta[i], float(E[i])) for i in np.where(E <= E.min() + 1e-9)[0]]
    return dict(h=h, t=float(t), q0=float(q0), q=float(q), L=float(-best.fun),
                active=act, raw=best)


if __name__ == "__main__":
    for k in [1.65, 1.7, 1.72, 1.75, 1.78, 1.8, 1.85, 1.9, 2.0]:
        o = optimize(k - 1)
        print(f"k={k}: h={o['h']:.3f} t={o['t']:.5f} q0={o['q0']:.5f} q={o['q']:.5f} "
              f"L/c={o['L']:.6f} nactive={len(o['active'])}")
