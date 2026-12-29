# -*- coding: utf-8 -*-
"""[探索/半证书] 对称静态混合族 primal 切平面 LP，可行域 D(1+h)。

复用 cutplane_static.py 的 10 变量对称族（设计均匀；各 outcome 动作混合，
按组归一化）。目标：min sup_D E(r)。LP 值是网格上的 sup（F 单位），
SLSQP 多起点细化；仍非严格域证书，仅定位候选 plan 与 margin。
"""
import os, sys, json
import numpy as np
from scipy.optimize import linprog, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)

C = 0.2
PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]


def acc_vec(r):
    r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
    return np.stack([1 - C * (r1 + r2 + r3),
                     1 - C + C * (r1 - r2 - r3),
                     1 - C + C * (r2 - r1 - r3),
                     1 - C + C * (r3 - r1 - r2)], axis=1)


def E_vec(r, x):
    a, b, cc, d, e, f, g, y, p, q = x
    A = acc_vec(r); reg = A.max(axis=1, keepdims=True) - A
    tot = np.zeros(len(r))
    for (i, j, k) in PAIRS:
        xi, xj = r[:, i], r[:, j]
        p00 = (1 - xi) * (1 - xj); p01 = (1 - xi) * xj
        p10 = xi * (1 - xj); p11 = xi * xj
        A10 = a * reg[:, 1+i] + b * reg[:, 1+j] + cc * reg[:, 1+k] + d * reg[:, 0]
        A01 = a * reg[:, 1+j] + b * reg[:, 1+i] + cc * reg[:, 1+k] + d * reg[:, 0]
        A11 = e * 0.5 * (reg[:, 1+i] + reg[:, 1+j]) + f * reg[:, 1+k] + g * reg[:, 0]
        A00 = 0.5 * y * (reg[:, 1+i] + reg[:, 1+j]) + p * reg[:, 1+k] + q * reg[:, 0]
        tot += p10 * A10 + p01 * A01 + p11 * A11 + p00 * A00
    return tot / 3


def feasible(r, h):
    r = np.asarray(r, dtype=float)
    return (np.all(r >= 0) and np.all(r <= 1) and
            max(1 - r[0] + r[1] + r[2], 1 - r[1] + r[0] + r[2],
                1 - r[2] + r[0] + r[1]) <= 1 + h + 1e-9)


def seed_worlds(h, N=28):
    g = np.linspace(0, 1, N + 1)
    pts = set()
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        for a in g:
            for b in g:
                c = a + b - h
                if c < -1e-12 or c > 1 + 1e-12:
                    continue
                r = [0, 0, 0]; r[j] = a; r[l] = b; r[i] = c
                if feasible(r, h):
                    pts.add(tuple(round(x, 9) for x in r))
    for t in np.linspace(0, 1, 61):
        for r in [(h, t, t), (t, h, t), (t, t, h), (t, t, t)]:
            if feasible(np.array(r), h):
                pts.add(tuple(round(x, 9) for x in r))
    return np.array(sorted(pts))


def solve_lp(W):
    M = np.zeros((len(W), 10))
    for t in range(10):
        x = np.zeros(10); x[t] = 1.0
        M[:, t] = E_vec(W, x)
    n = len(W)
    cobj = np.zeros(11); cobj[-1] = 1
    Aub = np.hstack([M, -np.ones((n, 1))])
    Aeq = np.zeros((3, 11)); Aeq[0, [0, 1, 2, 3]] = 1
    Aeq[1, [4, 5, 6]] = 1; Aeq[2, [7, 8, 9]] = 1
    res = linprog(cobj, A_ub=Aub, b_ub=np.zeros(n), A_eq=Aeq, b_eq=np.ones(3),
                  bounds=[(0, None)] * 11, method="highs")
    return res


def sup_of(x, h, GRID, n_top=25):
    v = E_vec(GRID, x)
    idx = v.argmax(); best = v[idx]; pt = GRID[idx]
    cons = [{'type': 'ineq', 'fun': lambda r: 1 + h - (1 - r[2] + r[0] + r[1])},
            {'type': 'ineq', 'fun': lambda r: r[0] - r[1]},
            {'type': 'ineq', 'fun': lambda r: r[1] - r[2]}]
    for s in np.argsort(-v)[:n_top]:
        try:
            res = minimize(lambda r: -E_vec(r.reshape(1, 3), x)[0], GRID[s],
                           method="SLSQP", bounds=[(0, 1)] * 3, constraints=cons,
                           options=dict(ftol=1e-15, maxiter=200))
            if -res.fun > best:
                best = -res.fun; pt = res.x
        except Exception:
            continue
    return best, pt


def analyze(kappa, iters=12):
    h = kappa - 1
    W = seed_worlds(h)
    GRID = seed_worlds(h, N=40)
    x = None
    last = None
    for it in range(iters):
        res = solve_lp(W)
        x = res.x[:10]
        s, pt = sup_of(x, h, GRID)
        if last and abs(s - last[1]) < 1e-9:
            break
        last = (res.fun, s, pt)
        W = np.vstack([W, pt.reshape(1, 3)])
    t_lp, sup, pt = last
    psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81
    return {"kappa": kappa, "h": h, "n_worlds": len(W),
            "lp_t_c": float(t_lp / C), "sup_c": float(sup / C), "psi": psi,
            "psi_minus_sup": float(psi - sup / C),
            "x": [float(v) for v in x], "worst_pt": [float(v) for v in pt],
            "beats_psi": bool(sup / C < psi - 1e-9)}


if __name__ == "__main__":
    out = {}
    for k in [1.67, 1.675, 1.68, 1.70, 1.75, 1.80, 2.0]:
        r = analyze(k)
        out[str(k)] = r
        print(f"κ={k} h={r['h']:.4f} ψ={r['psi']:.6f} LP-sup={r['sup_c']:.6f} "
              f"ψ−sup={r['psi_minus_sup']:.6f} beats={r['beats_psi']} "
              f"worst={np.round(r['worst_pt'], 3)}")
    json.dump(out, open(os.path.join(HERE, "witness_cutplane.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
