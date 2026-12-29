import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Scan rational kappa grid for platform equality Ls=Lq=2k-3 (Fraction exact)."""
import sys, os, json
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "static"))
sys.path.insert(0, os.path.join(BASE, "seq"))
import certify_static as cs
import certify_seq as cseq

C = F(1, 5)
HERE = os.path.dirname(os.path.abspath(__file__))


def feas(r, k):
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if 1 - r[i] + r[j] + r[l] > k + F(1, 10**9):
            return False
    return True


ts = [F(1, 5), F(1, 4), F(1, 3), F(3, 8), F(2, 5)]
rows = []
for q in range(0, 17):  # k = 3/2 + q/40, 1.50 .. 1.925 step .025
    k = F(3, 2) + F(q, 40)
    h = k - 1
    plat = 2 * k - 3
    best = None
    for t in ts:
        W = [[h, t, t], [t, h, t], [t, t, h]]
        if not all(feas(r, k) for r in W):
            continue
        w = [F(1, 3)] * 3
        Ls, info = cs.lower_bound_exact(W, w)
        Lq, _, _ = cseq.backward_induction(W, w)
        eq_s = Ls / C == plat
        eq_q = Lq / C == plat
        if best is None or Ls > best[0]:
            best = (Ls, Lq, t, eq_s, eq_q, info[0])
    Ls, Lq, t, eq_s, eq_q, design = best
    rows.append(dict(k=str(k), h=str(h), t=str(t), Ls_c=float(Ls / C),
                     Lq_c=float(Lq / C), plat=float(plat), eq_s=eq_s, eq_q=eq_q,
                     design=str(design),
                     shortfall_q=float(Lq / C - plat), shortfall_s=float(Ls / C - plat)))
    print(f"k={float(k):.3f} t={float(t):.3f} Ls/c={float(Ls/C):.4f} "
          f"Lq/c={float(Lq/C):.4f} plat={float(plat):.4f} eq=({eq_s},{eq_q}) "
          f"design={design}")

json.dump(rows, open(os.path.join(HERE, "platform_scan.json"), "w"), indent=1)
