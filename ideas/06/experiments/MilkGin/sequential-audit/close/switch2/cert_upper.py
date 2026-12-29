import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Seq upper bound: choose (m,n) in symmetric seq family by float grid sup,
then Bernstein B&B exact certificate over [0,1]^3 (valid looser bound over D(kappa)).

Usage: python cert_upper.py 1.7 [m] [n]
Prints float sup/c, B&B target and achieved bound.
"""
import sys, os, json
import numpy as np
from fractions import Fraction as F
from scipy.optimize import minimize

BASE = _ROOT
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, BASE)
sys.path.insert(0, os.path.join(BASE, "seq"))
sys.path.insert(0, HERE)
import seq_poly as sp
import seq_ub as ub
from exact_static import peval, ACC
from diag import grid_k

C = 0.2


def polys(m, n):
    return [sp.E_poly(am, F(m), F(n)) for am in range(4)]


def float_sup(m, n, G):
    Ps = polys(m, n)
    best = 0.0
    for r in G:
        rf = tuple(float(x) for x in r)
        v = max(float(peval(p, rf)) for p in Ps)
        if v > best:
            best = v
    return best


def optimize(kappa, G, starts):
    def obj(x):
        m, n = x
        if not (0 <= m <= 1 and 0 <= n <= 1):
            return 1.0
        return float_sup(m, n, G)
    best = None
    for x0 in starts:
        r = minimize(obj, x0, method="Nelder-Mead",
                     options=dict(xatol=1e-5, fatol=1e-9, maxiter=120))
        if best is None or r.fun < best.fun:
            best = r
    return best


def bnb(m, n, target_acc, max_boxes=200000):
    Ts = [ub.to_tensor(p) for p in polys(m, n)]
    ok, cnt, dep, worst = ub.certify(Ts, F(target_acc), max_boxes=max_boxes)
    return ok, cnt, dep, worst


if __name__ == "__main__":
    kappa = float(sys.argv[1])
    G = grid_k(41, kappa)
    if len(sys.argv) > 3:
        m, n = float(sys.argv[2]), float(sys.argv[3])
        r = None
    else:
        r = optimize(kappa, G, [(0.33, 0.1), (0.2, 0.2), (0.4, 0.0), (0.33, 0.3)])
        m, n = float(r.x[0]), float(r.x[1])
    sup = float_sup(m, n, G)
    print(f"kappa={kappa} m={m:.4f} n={n:.4f} float_sup/c={sup/C:.5f} "
          f"(acc {sup:.6f})", flush=True)
    # B&B target: float sup rounded up by 2%
    target = sup * F(102, 100)
    ok, cnt, dep, worst = bnb(m, n, target)
    print(f"B&B ok={ok} boxes={cnt} depth={dep} worst={float(worst):.6f} "
          f"target={float(target):.6f} Uq/c={float(worst)/C:.5f}", flush=True)
    json.dump(dict(kappa=kappa, m=m, n=n, float_sup=sup, bnb_ok=ok,
                   boxes=cnt, worst_acc=float(worst), target_acc=float(target)),
              open(os.path.join(HERE, "cert_upper.json"), "w"), indent=1)
