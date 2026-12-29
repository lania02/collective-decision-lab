import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Combine closed gap>0 certificates: exact Fraction lower bounds + recorded
B&B upper envelopes. Recomputes Ls/Lq; B&B worst/boxes carried from gap runs.
"""
import sys, os, json
from fractions import Fraction as F
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "static"))
sys.path.insert(0, os.path.join(BASE, "seq"))
import certify_static as cs
import certify_seq as cseq

C = F(1, 5)
HERE = os.path.dirname(os.path.abspath(__file__))

# kappa, t, recorded B&B (worst_acc float, boxes, m, n, design)
CLOSED = [
    ("17/10", "1/4", 0.06944382441197999, 764, 0.9984820285229958, 0.6729461422935283),
    ("33/20", "1/3", 0.056465983390808105, 2704, 1.0, 1.0),
]

out = []
for ks, ts, worst, boxes, m, n in CLOSED:
    k = F(ks); t = F(ts); h = k - 1
    worlds = [[h, t, t], [t, h, t], [t, t, h]]
    w = [F(1, 3)] * 3
    Ls, info = cs.lower_bound_exact(worlds, w)
    Lq, _, _ = cseq.backward_induction(worlds, w)
    margin = Ls - F(worst)
    rec = dict(kappa=ks, t=ts, worlds=[[str(x) for x in r] for r in worlds],
               weights=["1/3"] * 3, Ls_acc=str(Ls), Lq_acc=str(Lq),
               Ls_c=float(Ls / C), Lq_c=float(Lq / C),
               bnb_worst_acc=worst, bnb_boxes=boxes, m=m, n=n,
               margin_acc=float(margin), margin_c=float(margin / C),
               gap_lower_c=float(margin / C), design=list(map(str, info[0])))
    out.append(rec)
    print(f"k={ks} Ls/c={float(Ls/C):.5f} Uq/c={worst/C:.5f} "
          f"gap/c>={float(margin/C):.5f} boxes={boxes}")

json.dump(out, open(os.path.join(HERE, "gap_cert.json"), "w"), indent=1)
print("gap_cert.json written")
