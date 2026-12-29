import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Fine scan: every (k, t) Fraction equality Ls=Lq=2k-3; list equality locus."""
import os, json
from fractions import Fraction as F
BASE = _ROOT
sys_path = [os.path.join(BASE, "static"), os.path.join(BASE, "seq")]
import sys
for p in sys_path:
    sys.path.insert(0, p)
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


ts = [F(0), F(1, 6), F(1, 5), F(1, 4), F(1, 3), F(2, 5), F(3, 8)]
eq = []
for q in range(0, 21):  # k = 3/2 + q/80, 1.500..1.750 step .0125
    k = F(3, 2) + F(q, 80)
    h = k - 1
    plat = 2 * k - 3
    for t in ts:
        W = [[h, t, t], [t, h, t], [t, t, h]]
        if not all(feas(r, k) for r in W):
            continue
        w = [F(1, 3)] * 3
        Ls, _ = cs.lower_bound_exact(W, w)
        Lq, _, _ = cseq.backward_induction(W, w)
        if Ls / C == plat and Lq / C == plat:
            eq.append((str(k), str(t)))
            print(f"EQUAL k={float(k):.4f} t={float(t):.4f}")
print("locus:", eq)
json.dump(eq, open(os.path.join(HERE, "platform_eq_locus.json"), "w"))
