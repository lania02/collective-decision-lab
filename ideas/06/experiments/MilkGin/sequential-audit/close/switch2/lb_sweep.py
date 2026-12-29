import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Fine sweep of exact lower bounds over orbit mixtures (h,t,t), h=kappa-1.
Reports Ls/c, Lq/c, Ls-Lq per (kappa, t). Fraction exact.
"""
import sys, os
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
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if 1 - r[i] + r[j] + r[l] > kappa + F(1, 10**9):
            return False
    return True


def run(kappa, ts):
    h = kappa - 1
    rows = []
    for t in ts:
        worlds = orbit(h, t)
        if not all(feasible(r, kappa) for r in worlds):
            continue
        w = [F(1, 3)] * 3
        Ls, info = cstat.lower_bound_exact(worlds, w)
        Lq, _, _ = cseq.backward_induction(worlds, w)
        rows.append((t, Ls / C, Lq / C, (Ls - Lq) / C, info[0]))
    return rows


if __name__ == "__main__":
    ts = [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8), F(1, 2)]
    ks = [F(62, 40), F(161, 100), F(81, 50), F(163, 100), F(13, 8),
          F(165, 100), F(5, 3), F(17, 10)]
    for k in ks:
        print(f"=== kappa={float(k):.4f}")
        for t, Ls, Lq, g, d in run(k, ts):
            print(f"  t={float(t):.4f} Ls/c={float(Ls):.5f} Lq/c={float(Lq):.5f} "
                  f"Ls-Lq={float(g):+.5f} design={d}")
