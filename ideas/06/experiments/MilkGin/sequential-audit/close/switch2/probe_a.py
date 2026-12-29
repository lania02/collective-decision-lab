import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Probe kappa=1.625/1.62: exact lower orbit, float policy sup, worst chamber."""
import sys, os
from fractions import Fraction as F
import numpy as np
BASE = _ROOT
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "seq"))
sys.path.insert(0, os.path.join(BASE, "static"))
import certify_static as cs
import certify_seq as cseq
import seq_poly as sp
from exact_static import peval

C = F(1, 5)


def dmat(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 + r1 - r2 + r3,
                     1 + r1 + r2 - r3], axis=1)


def grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    d = dmat(R)
    return R[d[:, 1:].max(1) <= kappa + 1e-10]


def feas(r, k):
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if 1 - r[i] + r[j] + r[l] > k + F(1, 10**9):
            return False
    return True


def orbit(h, t):
    return [[h, t, t], [t, h, t], [t, t, h]]


for kf in ["13/8", "162/100", "81/50"]:
    k = F(kf)
    h = k - 1
    print(f"=== k={float(k)} h={float(h)} plat={float(2*k-3)}")
    best = None
    for t in [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8), F(2, 5), F(1, 2)]:
        W = orbit(h, t)
        if not all(feas(r, k) for r in W):
            continue
        w = [F(1, 3)] * 3
        Ls, info = cs.lower_bound_exact(W, w)
        Lq, _, _ = cseq.backward_induction(W, w)
        print(f"  t={float(t):.4f} Ls/c={float(Ls/C):.5f} Lq/c={float(Lq/C):.5f} "
              f"design={info[0]}")
        if best is None or Ls > best[0]:
            best = (Ls, Lq, t, W)
    Ls, Lq, t, W = best
    print(f"  BEST Ls/c={float(Ls/C):.5f} Lq/c={float(Lq/C):.5f} t={float(t)}")

    # float policy sup on grid, coarse optimizer over m,n
    G = grid_k(41, float(k))
    print(f"  grid n={len(G)}")
    # regret vectors per point, chambers
    R = G
    maj = 1 - 0.2 * R.sum(1)
    acc = [maj]
    for i in range(3):
        acc.append(1 - 0.2 + 0.2 * (R[:, i] - R[:, [j for j in range(3) if j != i][0]]
                                        - R[:, [j for j in range(3) if j != i][1]]))
    acc = np.stack(acc, 1)
    bestacc = acc.max(1, keepdims=True)
    reg = bestacc - acc  # W x 4 regret
    # chamber: argmax
    am = acc.argmax(1)
    # policy E for given m,n: evaluate 4 chamber polys per point
    def eval_pol(m, n):
        Ps = [sp.E_poly(a, F(m), F(n)) for a in range(4)]
        out = np.zeros(len(R))
        for a in range(4):
            mask = am == a
            if mask.any():
                out[mask] = [peval(Ps[a], [F(float(x)) for x in r]) for r in R[mask]]
        return out
    bestu = None
    for m in [0.5, 0.75, 1.0]:
        for n in [0.0, 0.25, 0.5, 0.75, 1.0]:
            v = float(eval_pol(m, n).max())
            if bestu is None or v < bestu[0]:
                bestu = (v, m, n)
    print(f"  coarse float sup acc={bestu[0]:.5f} m={bestu[1]} n={bestu[2]} "
          f"target Ls={float(Ls):.5f}")
    # chamber distribution of worst points under best policy
    v = eval_pol(bestu[1], bestu[2])
    order = np.argsort(v)[-10:]
    print("  worst pts: am counts", np.bincount(am[order], minlength=4),
          "vals", np.round(v[order], 4))
