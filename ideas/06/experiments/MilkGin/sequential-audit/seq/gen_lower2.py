import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Rationalize LP dual worlds/weights, exact Fraction induction, sweep denominators."""
import numpy as np, sys, fractions
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import cutplane_seq as cp
from scipy.optimize import linprog
from seq_core import backward_induction, feasible

W = np.load(_os.path.join(_ROOT, "seq", "cutplane_W.npy"))
rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
m = np.clip(-np.asarray(res.ineqlin.marginals), 0, None)
idx = [i for i in range(len(W)) if m[i] > 1e-4]
raw_w = [tuple(float(x) for x in W[i]) for i in idx]
raw_l = [float(m[i]) for i in idx]
print("k=", len(idx), "sum weight", sum(raw_l))

def rat(x, D):
    return fractions.Fraction(int(round(x*D)), D)

for D in [64, 80, 96, 120, 160, 200, 240]:
    worlds = [tuple(rat(x, D) for x in w) for w in raw_w]
    if not all(feasible(tuple(float(x) for x in w)) for w in worlds):
        print("D", D, "infeasible"); continue
    # weights: rational proportional; choose common denom from normalized proportions
    sw = sum(raw_l)
    prop = [x/sw for x in raw_l]
    # pick denom D_w, round
    for Dw in [100, 787, 1000, 10000]:
        ww = [fractions.Fraction(int(round(p*Dw)), Dw) for p in prop]
        s = sum(ww)
        ww = [x/s for x in ww]
        try:
            out = backward_induction(worlds, ww)
            L = float(out['L'])
            print(f"D={D} Dw={Dw} L={L:.8f}")
        except Exception as e:
            print("D", D, "err", e)
