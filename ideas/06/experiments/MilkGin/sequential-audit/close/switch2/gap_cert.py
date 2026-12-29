import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Round-2 gap>0 certificate: exact static lower Ls (orbit mixture, Fraction)
vs seq B&B upper U_q over D(kappa) (Bernstein, Fraction, domain pruning).

Usage: python gap_cert.py 1.625 1.62 1.615 1.61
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
import certify_static as cstat
import certify_seq as cseq
from exact_static import peval

C = F(1, 5)
CF = 0.2


def dmat(R):
    r1, r2, r3 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([r1 + r2 + r3, 1 - r1 + r2 + r3, 1 + r1 - r2 + r3,
                     1 + r1 + r2 - r3], axis=1)


def grid_k(N, kappa):
    g = np.linspace(0, 1, N)
    R = np.stack(np.meshgrid(g, g, g, indexing='ij'), axis=-1).reshape(-1, 3)
    d = dmat(R)
    return R[d[:, 1:].max(1) <= kappa + 1e-10]


def polys(m, n):
    return [sp.E_poly(am, F(m), F(n)) for am in range(4)]


def _pf(p, G):
    s = np.zeros(len(G))
    for (i, j, k), v in p.items():
        s += float(v) * G[:, 0]**i * G[:, 1]**j * G[:, 2]**k
    return s


def float_sup(m, n, G):
    Ps = polys(m, n)
    return max(float(_pf(p, G).max()) for p in Ps)


def _feas(r, kappa):
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if 1 - r[i] + r[j] + r[l] > kappa + F(1, 10**9):
            return False
    return True


def best_lower(kappa, ts):
    """Max exact static lower Ls over orbit (h,t,t) mixtures; return record."""
    h = kappa - 1
    best = None
    for t in ts:
        worlds = [[h, t, t], [t, h, t], [t, t, h]]
        if not all(_feas(r, kappa) for r in worlds):
            continue
        w = [F(1, 3)] * 3
        Ls, info = cstat.lower_bound_exact(worlds, w)
        Lq, _, _ = cseq.backward_induction(worlds, w)
        if best is None or Ls > best[0]:
            best = (Ls, Lq, t, worlds, info)
    return best


def feasible_box_k(a, b, kappa):
    """Box intersects D(kappa): prune only if min(r_j+r_l-r_i) in box > km."""
    km = kappa - 1
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > km + F(1, 10**9):
            return False
    return True


def bnb_kappa(Ts, kappa, target, max_boxes=120000):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = ub.bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1; worst = F(0)
    while pq:
        neg, depth, _, a, b = heapq.heappop(pq)
        ubcur = -neg
        if ubcur <= target:
            worst = max(worst, ubcur)
            continue
        if not feasible_box_k(a, b, kappa):
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not feasible_box_k(aa, bb, kappa):
                continue
            u = ub.bound_box(Ts, aa, bb)
            cnt += 1
            if u <= target:
                worst = max(worst, u)
            else:
                heapq.heappush(pq, (-u, depth + 1, cnt, aa, bb))
            if cnt > max_boxes:
                return False, cnt, worst
    return True, cnt, worst


def optimize(kappa, G):
    def obj(x):
        m, n = x
        if not (0 <= m <= 1 and 0 <= n <= 1):
            return 1.0
        return float_sup(m, n, G)
    best = None
    for x0 in [(1.0, 1.0), (0.33, 0.1), (0.2, 0.2), (0.4, 0.0)]:
        r = minimize(obj, x0, method="Nelder-Mead",
                     options=dict(xatol=1e-4, fatol=1e-8, maxiter=60))
        if best is None or r.fun < best.fun:
            best = r
    return best.x[0], best.x[1], best.fun


if __name__ == "__main__":
    ks = [F(s) if '/' not in s else F(*s.split('/')) for s in sys.argv[1:]]
    ts = [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8), F(1, 2)]
    report = []
    for k in ks:
        t0 = time.time()
        Ls, Lq, t, worlds, info = best_lower(k, ts)
        G = grid_k(41, float(k))
        m, n, fsup = optimize(k, G)
        Ts = [ub.to_tensor(p) for p in polys(m, n)]
        ok, cnt, worst = bnb_kappa(Ts, k, Ls)
        rec = dict(kappa=float(k), t=str(t), Ls_acc=str(Ls), Lq_acc=str(Lq),
                   Ls_c=float(Ls / C), Lq_c=float(Lq / C), m=float(m), n=float(n),
                   float_sup_acc=fsup, bnb_ok=ok, boxes=cnt,
                   worst_acc=float(worst), worst_c=float(worst / C),
                   margin_acc=float(Ls - worst), dt=time.time() - t0,
                   design=list(map(str, info[0])))
        report.append(rec)
        print(f"k={float(k):.4f} t={float(t):.4f} Ls/c={float(Ls/C):.5f} "
              f"Lq/c={float(Lq/C):.5f} m={m:.3f} n={n:.3f} floatUq/c={fsup/C:.5f} "
              f"B&B ok={ok} boxes={cnt} worst/c={float(worst/C):.5f} "
              f"margin={float(Ls-worst):.5f} ({rec['dt']:.1f}s)", flush=True)
    json.dump(report, open(os.path.join(HERE, "gap_cert.json"), "w"), indent=1,
              default=float)
