import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Exact lower-bound search over hand-built rational world mixtures.

Static Ls: enumerate 6 designs x deterministic rules (certify_static).
Seq Lq: backward induction (certify_seq). All Fraction exact.
Worlds: orbit of (h,t,t) with h=kappa-1, optional uniform (u,u,u).
"""
import sys, os, itertools
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "static"))
sys.path.insert(0, os.path.join(BASE, "seq"))
import certify_static as cstat
import certify_seq as cseq

C = F(1, 5)


def orbit(h, t):
    return [[h, t, t], [t, h, t], [t, t, h]]


def feasible(r, kappa):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        d = 1 - r[i] + r[j] + r[l]
        if d > kappa + F(1, 10**9):
            return False
    return all(F(0) <= x <= 1 for x in r)


def eval_mixture(worlds, weights, kappa):
    for r in worlds:
        assert feasible(r, kappa), f"infeasible {r} k={kappa}"
    Ls, info = cstat.lower_bound_exact(worlds, weights)
    Lq, _, _ = cseq.backward_induction(worlds, weights)
    return Ls, Lq, info


def frac(x):
    return F(x)


if __name__ == "__main__":
    # kappa -> grid of t for orbit (h,t,t), h=kappa-1
    cases = [
        (F(16, 10), [F(1, 8), F(1, 4), F(1, 3), F(3, 8), F(1, 2)]),
        (F(13, 8), [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8)]),
        (F(17, 10), [F(1, 8), F(1, 4), F(1, 3), F(3, 8)]),
    ]
    for kappa, ts in cases:
        h = kappa - 1
        print(f"=== kappa={float(kappa):.4f} h={float(h):.4f}")
        best = None
        for t in ts:
            worlds = orbit(h, t)
            w = [F(1, 3)] * 3
            try:
                Ls, Lq, info = eval_mixture(worlds, w, kappa)
            except AssertionError as e:
                print("  t=", float(t), "skip", e); continue
            print(f"  t={float(t):.4f} Ls/c={float(Ls/C):.5f} Lq/c={float(Lq/C):.5f} "
                  f"gap≥{(float(Ls-Lq)/C):.5f} design={info[0]}")
            if best is None or Ls > best[0]:
                best = (Ls, Lq, t, info)
        print(f"  BEST t={float(best[2]):.4f} Ls/c={float(best[0]/C):.5f} "
              f"Lq/c={float(best[1]/C):.5f}")
