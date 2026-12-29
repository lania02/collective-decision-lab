import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Isolate rationalization: world grid denom vs weight denom; exact Fraction induction."""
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
raw = [tuple(float(x) for x in W[i]) for i in idx]
wl = [float(m[i]) for i in idx]

def run(Dw, Dx):
    if Dx is None:
        worlds = [tuple(fractions.Fraction(x) for x in w) for w in raw]
    else:
        worlds = [tuple(fractions.Fraction(int(round(x*Dx)), Dx) for x in w) for w in raw]
    if Dw is None:
        weights = [fractions.Fraction(x) for x in wl]
    else:
        weights = [fractions.Fraction(int(round(x*Dw)), Dw) for x in wl]
    out = backward_induction(worlds, weights)
    return float(out['L'])

print("raw/raw", run(None, None))
for Dx in [1000, 2000, 5000, 10000, 100000]:
    print("Dx", Dx, "raw weights:", run(None, Dx))
for Dw in [1000, 10000, 100000]:
    print("Dw", Dw, "raw worlds:", run(Dw, None))
for Dw, Dx in [(10000,10000),(100000,10000),(100000,100000),(1000000,100000)]:
    print("Dw", Dw, "Dx", Dx, run(Dw, Dx))
