import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Probe Bernstein B&B for candidate rational strategies, D and full cube."""
import sys, os, time
from fractions import Fraction as F
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as sp
import seq_ub as ub

def run(m, n, target, cube=False, max_boxes=200000):
    polys = [sp.E_poly(a, m, n) for a in range(4)]
    Ts = [ub.to_tensor(p) for p in polys]
    if cube:
        ub.feasible_box = lambda a, b: True
    t0 = time.time()
    ok, cnt, dep, worst = ub.certify(Ts, target, max_boxes=max_boxes)
    dt = time.time() - t0
    print(f"  m={m} n={n} cube={cube} target={float(target):.9f} ok={ok} boxes={cnt} depth={dep} worst={float(worst):.9f} t={dt:.1f}s")
    return ok, cnt, dep, worst

for m, n in [(F(369,10000), F(59815,100000))]:
    for tD in [F(82624,1000000), F(826236,10000000), F(826235,10000000), F(826234,10000000)]:
        run(m, n, tD, cube=False)
