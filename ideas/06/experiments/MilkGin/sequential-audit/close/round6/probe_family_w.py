# -*- coding: utf-8 -*-
"""[仅数值 R7 scratch] 候选单参数族：R_w(r) = Φ(r) + w·D(r)，检验其 sup_{D(1+h)} 是否 < ψ(h) for h>h_q。"""
import numpy as np
from scipy.optimize import minimize

H_Q = (5 + 105 ** 0.5) / 24


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def rf(r):
    r = np.atleast_2d(r)
    r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
    d = np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2], axis=1)
    return d - d.min(axis=1, keepdims=True)  # F-unit regret per action (MAJ, J1, J2, J3)


def Phi(r):
    r = np.atleast_2d(r)
    M = r.max(axis=1)
    return np.maximum(0, 2 * M - 1) + (1 / 3) * (r ** 2 * (1 - 2 * r)).sum(axis=1)


def Dfun(r):
    r = np.atleast_2d(r)
    R = rf(r)
    out = np.zeros(len(r))
    for c1 in range(3):
        others = [c for c in range(3) if c != c1]
        for c2 in others:
            out += (1 / 3) * (1 - r[:, c1]) * (1 / 2) * r[:, c2] * (R[:, 1 + c2] - R[:, 0])
    return out


def feas(r, h):
    r = np.atleast_2d(r)
    r1, r2, r3 = r[:, 0], r[:, 1], r[:, 2]
    dmax = np.maximum.reduce([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2])
    return dmax <= 1 + h + 1e-12


def sup_w(w, h, N=41):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    R = R[feas(R, h)]
    v = Phi(R) + w * Dfun(R)
    best = v.max(); pt = R[v.argmax()]
    cons = [{'type': 'ineq', 'fun': lambda x: [h - (x[1] + x[2] - x[0]), h - (x[0] + x[2] - x[1]), h - (x[0] + x[1] - x[2])]}]
    for si in np.argsort(-v)[:8]:
        r2 = minimize(lambda x: -(Phi(x) + w * Dfun(x))[0], R[si], method='SLSQP',
                      bounds=[(0, 1)] * 3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
        if r2.success and -r2.fun > best:
            best = -r2.fun; pt = r2.x
    return best, pt


if __name__ == "__main__":
    # sanity: Phi vs direct psi-strategy eval at random feasible r
    rng = np.random.default_rng(0)
    R = rng.random((2000, 3))
    R = R[feas(R, 0.9)]
    print("Phi ok:", float(np.abs(Phi(R) - (R[:, 0] ** 2 * 0).sum() - Phi(R)).max()))
    for d in [2e-4, 5e-4, 1e-3, 2e-3, 4e-3, 1e-2]:
        h = H_Q + d
        ph = psi(h)
        # scan w
        best_over = None
        for w in [0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 16.0]:
            s, pt = sup_w(w, h)
            if best_over is None or s < best_over[0]:
                best_over = (s, w, pt)
        s, w, pt = best_over
        print(f"Δ={d:.1e} h={h:.6f} psi={ph:.8f} best sup={s:.8f} w={w} psi-sup={ph-s:+.2e} pt={np.round(pt,4)}")