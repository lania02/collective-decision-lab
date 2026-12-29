import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Scan symmetric dual worlds (3 permutations of (h,l,l) + flat q) for float lower bound."""
import numpy as np, sys
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
from seq_core import float_induction, feasible

def dual_worlds(h, l, q):
    return [(h,l,l),(l,h,l),(l,l,h),(q,q,q)]

def eval_dual(h, l, q, alpha):
    w = [alpha, alpha, alpha, 1-3*alpha]
    worlds = dual_worlds(h,l,q)
    if not all(feasible(x) for x in worlds):
        return -1.0
    val, pol = float_induction(worlds, w)
    return val

if __name__=='__main__':
    best=(-1,None)
    for h in np.linspace(0.86,0.88,17):
        for l in np.linspace(0.285,0.300,16):
            for q in np.linspace(0.055,0.072,12):
                for alpha in np.linspace(0.2,0.32,13):
                    v=eval_dual(h,l,q,alpha)
                    if v>best[0]: best=(v,(h,l,q,alpha))
    print("best float", best[0], best[1])
    # local refine
    h,l,q,al=best[1]
    for h2 in np.linspace(h-0.004,h+0.004,9):
        for l2 in np.linspace(l-0.004,l+0.004,9):
            for q2 in np.linspace(q-0.004,q+0.004,9):
                for a2 in np.linspace(al-0.02,al+0.02,9):
                    v=eval_dual(h2,l2,q2,a2)
                    if v>best[0]: best=(v,(h2,l2,q2,a2))
    print("refined", best[0], best[1])
