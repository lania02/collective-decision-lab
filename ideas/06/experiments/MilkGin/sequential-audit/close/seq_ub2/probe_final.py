import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Capture exact B&B results for final targets."""
import sys, os, time
from fractions import Fraction as F
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as sp
import seq_ub as ub

M = F(369, 10000)
N = F(59815, 100000)

def certify(m, n, target, cube=False):
    polys = [sp.E_poly(a, m, n) for a in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    if cube:
        ub.feasible_box = lambda a, b: True
    t0 = time.time()
    ok, cnt, dep, worst = ub.certify(Ts, target, max_boxes=200000)
    dt = time.time() - t0
    return ok, cnt, dep, worst, dt

for label, tgt, cube in [("D", F(826234, 10000000), False),
                          ("cube", F(826246, 10000000), True)]:
    ok, cnt, dep, worst, dt = certify(M, N, tgt, cube)
    print(f"{label}: ok={ok} boxes={cnt} depth={dep} worst={worst} ={float(worst):.10f} t={dt:.1f}s")
