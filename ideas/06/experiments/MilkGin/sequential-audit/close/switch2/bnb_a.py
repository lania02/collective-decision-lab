import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Round-3: chamber-aware Bernstein B&B for seq policy at kappa near 1.62.

Bound per box uses only chamber polynomials consistent with the box's chamber
possibilities; D(kappa) pruning. Reuses seq_ub Bernstein machinery.
Usage: python bnb_a.py 1.62 1.625
"""
import sys, os, json, heapq, time
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
BASE = _ROOT
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "seq"))
sys.path.insert(0, os.path.join(BASE, "static"))
import seq_poly as sp
import seq_ub as ub
import certify_static as cs
import certify_seq as cseq

C = F(1, 5)
HALF = F(1, 2)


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


def best_lower(k, ts):
    h = k - 1
    best = None
    for t in ts:
        W = [[h, t, t], [t, h, t], [t, t, h]]
        if not all(feas(r, k) for r in W):
            continue
        w = [F(1, 3)] * 3
        Ls, info = cs.lower_bound_exact(W, w)
        Lq, _, _ = cseq.backward_induction(W, w)
        if best is None or Ls > best[0]:
            best = (Ls, Lq, t, W)
    return best


def chamber_polys(a, b):
    """Indices of chamber polys possible in box."""
    # MAJ only?
    if b[0] <= HALF and b[1] <= HALF and b[2] <= HALF:
        return [0]
    cand = []
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if a[i] >= HALF and a[i] >= b[j] and a[i] >= b[l]:
            cand.append(i + 1)
    if cand:
        return cand
    return [0, 1, 2, 3]


def bound_box_chamber(Ts, a, b):
    idx = chamber_polys(a, b)
    return max(ub.bern_on_box(Ts[i], a, b) for i in idx)


def feas_box_k(a, b, k):
    km = k - 1
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if a[j] + a[l] - b[i] > km + F(1, 10**9):
            return False
    return True


def bnb(Ts, k, target, max_boxes=120000):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = bound_box_chamber(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1; worst = F(0)
    while pq:
        neg, _, _, a, b = heapq.heappop(pq)
        ubcur = -neg
        if ubcur <= target:
            worst = max(worst, ubcur); continue
        if not feas_box_k(a, b, k):
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        # split at 1/2 plane if crossing it on the longest axis, else midpoint
        if a[ax] < HALF < b[ax]:
            mid = HALF
        else:
            mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not feas_box_k(aa, bb, k):
                continue
            u = bound_box_chamber(Ts, aa, bb)
            cnt += 1
            if u <= target:
                worst = max(worst, u)
            else:
                heapq.heappush(pq, (-u, 1, cnt, aa, bb))
            if cnt > max_boxes:
                return False, cnt, worst
    return True, cnt, worst


def _pf(p, G):
    s = np.zeros(len(G))
    for (i, j, k2), v in p.items():
        s += float(v) * G[:, 0]**i * G[:, 1]**j * G[:, 2]**k2
    return s


def float_sup(m, n, G):
    Ps = [sp.E_poly(am, F(m), F(n)) for am in range(4)]
    return max(float(_pf(p, G).max()) for p in Ps)


def optimize(k, G):
    def obj(x):
        m, n = x
        if not (0 <= m <= 1 and 0 <= n <= 1):
            return 1.0
        return float_sup(m, n, G)
    best = None
    for x0 in [(1, 1), (0.5, 0.5), (0.3, 0.1), (0.75, 0.0)]:
        r = minimize(obj, x0, method="Nelder-Mead",
                     options=dict(xatol=1e-4, fatol=1e-8, maxiter=60))
        if best is None or r.fun < best.fun:
            best = r
    return best.x[0], best.x[1], best.fun


if __name__ == "__main__":
    ts = [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8), F(2, 5)]
    out = []
    for s in sys.argv[1:]:
        k = F(s)
        t0 = time.time()
        Ls, Lq, t, W = best_lower(k, ts)
        G = grid_k(41, float(k))
        m, n, fsup = optimize(k, G)
        Ts = [ub.to_tensor(sp.E_poly(am, F(m), F(n))) for am in range(4)]
        ok, cnt, worst = bnb(Ts, k, Ls)
        rec = dict(kappa=float(k), t=str(t), Ls_acc=str(Ls), Lq_acc=str(Lq),
                   Ls_c=float(Ls / C), Lq_c=float(Lq / C), m=float(m), n=float(n),
                   float_sup_acc=fsup, ok=ok, boxes=cnt, worst_acc=float(worst),
                   worst_c=float(worst / C), margin_acc=float(Ls - worst),
                   dt=time.time() - t0)
        out.append(rec)
        print(f"k={float(k):.4f} Ls/c={float(Ls/C):.5f} m={m:.3f} n={n:.3f} "
              f"float={fsup/C:.5f} B&B ok={ok} boxes={cnt} worst/c="
              f"{float(worst/C):.5f} margin={float(Ls-worst):.5f} "
              f"({rec['dt']:.1f}s)", flush=True)
    json.dump(out, open(os.path.join(HERE, "bnb_a.json"), "w"), indent=1, default=float)
