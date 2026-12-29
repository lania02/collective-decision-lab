import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Platform lower-bound scan: orbit (h,t,t) prior, exact Ls/c, Lq/c vs 2k-3.
Fraction exact. Prints shortfall Lq-(2k-3) in d-units.
"""
import sys, os
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "static"))
sys.path.insert(0, os.path.join(BASE, "seq"))
import certify_static as cs
import certify_seq as cseq

C = F(1, 5)


def orbit(h, t):
    return [[h, t, t], [t, h, t], [t, t, h]]


def feas(r, k):
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if 1 - r[i] + r[j] + r[l] > k + F(1, 10**9):
            return False
    return True


if __name__ == "__main__":
    ks = [F(3, 2), F(61, 40), F(31, 20), F(63, 40), F(8, 5), F(161, 100),
          F(13, 8), F(163, 100), F(5, 3)]
    ts = [F(1, 8), F(1, 6), F(1, 4), F(1, 3), F(3, 8), F(2, 5), F(1, 2)]
    for k in ks:
        h = k - 1
        plat = 2 * k - 3
        row = []
        for t in ts:
            W = orbit(h, t)
            if not all(feas(r, k) for r in W):
                row.append("  --  "); continue
            w = [F(1, 3)] * 3
            Ls, _ = cs.lower_bound_exact(W, w)
            Lq, _, _ = cseq.backward_induction(W, w)
            row.append(f"{float(Lq/C):.4f}/{float(Ls/C):.4f}"
                       f"(q-plat {float(Lq/C-plat):+.4f})")
        print(f"k={float(k):.3f} plat={float(plat):.3f} h={float(h):.3f}")
        for t, s in zip(ts, row):
            print(f"   t={float(t):.4f}  {s}")
