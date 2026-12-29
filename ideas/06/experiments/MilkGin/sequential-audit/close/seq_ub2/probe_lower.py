import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Check exact finite-game value for dual support at various rationalization denominators."""
import numpy as np, sys, os
from fractions import Fraction as F
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import certify_seq as CERT

BASE = _ROOT
W = np.load(BASE + r"\seq\cutplane_W.npy")
idx = np.load(BASE + r"\close\seq_ub2\dual_idx.npy")
pts = W[idx]

# dual lambdas from probe_dual: recompute marginals
import cutplane_seq as cp
from scipy.optimize import linprog
rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
lam = -np.asarray(res.ineqlin.marginals)
lam = lam[idx]
print("LP", res.fun)

def evaluate(denom_w, denom_l, verbose=False):
    worlds = []
    for p in pts:
        worlds.append([F(int(round(x*denom_w)), denom_w) for x in p])
    lw = lam / lam.sum()
    weights = [F(int(round(x*denom_l)), denom_l) for x in lw]
    s = sum(weights)
    weights = [w/s for w in weights]
    L, _, _ = CERT.backward_induction(worlds, weights)
    return L, worlds, weights

for dw in (10**5, 10**6, 10**7, 10**8):
    for dl in (10**5, 10**7):
        L, _, _ = evaluate(dw, dl)
        print(f"denom_w={dw} denom_l={dl}: L={float(L):.10f}  {L}")

# check feasibility of high-precision worlds
L, worlds, weights = evaluate(10**7, 10**7)
print("\nfeasibility check:")
for w in worlds:
    acc = [1-CERT.C + CERT.C*(w[i]-w[j]-w[k]) for i,j,k in [(0,1,2),(1,0,2),(2,0,1)]]
    print(" ", [float(a) for a in w], "min acc", min(float(a) for a in acc))
