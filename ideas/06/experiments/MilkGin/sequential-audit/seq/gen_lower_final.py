import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Produce final lower-certificate rational worlds/weights and exact L; dump JSON."""
import numpy as np, sys, fractions, json
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import cutplane_seq as cp
from scipy.optimize import linprog
from seq_core import backward_induction, feasible

BASE = _os.path.join(_ROOT, "seq")
W = np.load(BASE + r"\cutplane_W.npy")
rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
m = np.clip(-np.asarray(res.ineqlin.marginals), 0, None)
idx = [i for i in range(len(W)) if m[i] > 1e-4]
raw = [tuple(float(x) for x in W[i]) for i in idx]
wl = [float(m[i]) for i in idx]

DX, DW = 100000, 1000000
worlds = [tuple(fractions.Fraction(int(round(x*DX)), DX) for x in w) for w in raw]
weights = [fractions.Fraction(int(round(x*DW)), DW) for x in wl]
# normalize weights exactly
sw = sum(weights); weights = [w/sw for w in weights]
for w in worlds:
    assert feasible(tuple(float(x) for x in w)), w
out = backward_induction(worlds, weights)
L = out['L']
print("L exact", L, "float", float(L))
print("weights sum", sum(weights))
cert_worlds = [[f"{w.numerator}/{w.denominator}" for w in w] for w in worlds]
cert_weights = [f"{w.numerator}/{w.denominator}" for w in weights]
json.dump({"worlds": cert_worlds, "weights": cert_weights, "value": f"{L.numerator}/{L.denominator}"},
          open(BASE + r"\lower_cand.json", "w"), indent=1)
print(json.dumps({"worlds": cert_worlds, "weights": cert_weights}, indent=1))
