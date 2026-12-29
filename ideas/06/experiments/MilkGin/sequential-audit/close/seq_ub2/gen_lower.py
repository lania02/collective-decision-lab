import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Generate refined finite-world lower certificate (denom 10^7), verify exact value."""
import numpy as np, sys, os, json
from fractions import Fraction as F
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import certify_seq as CERT
import cutplane_seq as cp
from scipy.optimize import linprog

BASE = _ROOT
W = np.load(BASE + r"\seq\cutplane_W.npy")
idx = np.load(BASE + r"\close\seq_ub2\dual_idx.npy")

rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
lam = -np.asarray(res.ineqlin.marginals)[idx]
pts = W[idx]
print("LP", res.fun, "n worlds", len(pts))

DW = DL = 10**7
worlds = [[F(int(round(x*DW)), DW) for x in p] for p in pts]
lw = lam / lam.sum()
weights = [F(int(round(x*DL)), DL) for x in lw]
s = sum(weights)
weights = [w/s for w in weights]
assert sum(weights) == 1

# feasibility
for w in worlds:
    acc = [1-CERT.C + CERT.C*(w[i]-w[j]-w[k]) for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]]
    assert min(acc) >= CERT.FLOOR, w
    assert all(F(0) <= x <= 1 for x in w)

L, node_best, leaf_best = CERT.backward_induction(worlds, weights)
print("exact L =", L, "=", float(L))
print("sum weights", sum(weights))
print("L - LP =", float(L - res.fun))

out = {
    "worlds": [[str(x) for x in w] for w in worlds],
    "weights": [str(w) for w in weights],
    "value": str(L),
}
with open(BASE + r"\seq\lower_cand2.json", "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print("written lower_cand2.json")
