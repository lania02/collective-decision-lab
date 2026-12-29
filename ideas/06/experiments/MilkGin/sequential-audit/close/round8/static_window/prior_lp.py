# -*- coding: utf-8 -*-
"""[数值探针] 对偶先验 LP：在 D(κ) 网格上求使 min_σ E_λ(σ) 最大的世界分布 λ。
F 单位：悔损 R_a = d_a − min_b d_b；比较 v/c 与 ψ(h)。不构成证书。"""
import os, sys, itertools
import numpy as np
from scipy.optimize import linprog

C = 0.2
DES = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def acc(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([1-C*(r1+r2+r3), 0.8+C*(r1-r2-r3), 0.8+C*(r2-r1-r3),
                     0.8+C*(r3-r1-r2)], axis=1)


def reg(R):
    a = acc(R)
    return a.max(1, keepdims=True) - a


def probs(R, d):
    if d[0] == d[1]:
        ri = R[:, d[0]]
        return np.stack([(1-ri)**2, 2*ri*(1-ri), ri**2], axis=1)
    ri, rj = R[:, d[0]], R[:, d[1]]
    return np.stack([(1-ri)*(1-rj), (1-ri)*rj, ri*(1-rj), ri*rj], axis=1)


def Emat(W):
    G = reg(W); rows = []
    for d in DES:
        P = probs(W, d); no = P.shape[1]
        for rule in itertools.product(range(4), repeat=no):
            E = np.zeros(len(W))
            for o in range(no):
                E += P[:, o] * G[:, rule[o]]
            rows.append(E)
    return np.array(rows)


def grid_k(N, k):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    d = np.stack([1-R[:, 0]+R[:, 1]+R[:, 2], 1-R[:, 1]+R[:, 0]+R[:, 2],
                  1-R[:, 2]+R[:, 0]+R[:, 1]], axis=1)
    return R[d.max(1) <= k + 1e-12]


def psi(h):
    return 2*h - 1 + h*h*(1-2*h)/3 + 2/81


def solve(kappa, N=31):
    W = grid_k(N, kappa); E = Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw+1); cobj[-1] = -1
    Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
    Aeq = np.zeros((1, nw+1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
    bounds = [(0, None)]*nw + [(None, None)]
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=bounds, method='highs')
    lam = res.x[:nw]; v = res.x[-1]
    sup = lam > 1e-12
    h = kappa - 1
    return dict(kappa=kappa, h=h, v_c=v/C, psi=psi(h),
                gap=psi(h)-v/C, support=int(sup.sum()),
                worlds=[(np.round(W[i], 4).tolist(), round(float(lam[i]), 5))
                         for i in np.where(sup)[0]])


if __name__ == "__main__":
    for k in [1.675, 1.677, 1.678, 1.70, 1.75, 1.80]:
        r = solve(k, N=31)
        print(f"κ={k}: best prior min/c={r['v_c']:.5f} ψ/c={r['psi']:.5f} "
              f"gap(ψ−v)={r['gap']:.5f} support={r['support']}")
        for w, l in r["worlds"]:
            print("    ", w, l)
