import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Re-solve cutting-plane LP, extract dual support (sign of marginals)."""
import numpy as np, sys, os
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import cutplane_seq as cp
from scipy.optimize import linprog

BASE = _os.path.join(_ROOT, "seq")
W = np.load(BASE + r"\cutplane_W.npy")
print("W", W.shape)

rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
print("LP value", res.fun)
mar = np.asarray(res.ineqlin.marginals)
print("marginal min/max", mar.min(), mar.max())
for thr in (1e-8, 1e-7, 1e-6, 1e-5):
    pos = np.where(mar > thr)[0]
    neg = np.where(mar < -thr)[0]
    print(f"thr={thr}: pos={len(pos)} neg={len(neg)}")

# dual weight lambda = -marginals (scipy: marginals <=0 for A_ub)
lam = -mar
keep = lam > 1e-7
idx = np.where(keep)[0]
print("n keep", len(idx), "sum lambda", lam[idx].sum())
order = idx[np.argsort(-lam[idx])]
for i in order[:40]:
    print(f"  lam={lam[i]:.6f} w={np.round(W[i],6)}")
np.save(_os.path.join(_ROOT, "close", "seq_ub2", "dual_idx.npy"), idx)
