import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import sys, numpy as np
from scipy.optimize import linprog
sys.path.insert(0, _os.path.join(_ROOT, "close"))
import scan_kappa as sk, cutplane_seq as cp
np.set_printoptions(precision=6, suppress=True)
k=1.52
W = sk.grid_k(22, k)
print("W size", len(W))
# check rows at z from previous run? redo LP single shot
rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ, bounds=[(0,None)]*cp.NV, method='highs')
z=res.x; print("LP", res.fun, res.status, res.message)
Ew = cp.batch_E(z, W)
print("max over W", Ew.max(), "at", W[Ew.argmax()])
rowmax = (rows@z).max()
print("row@z max", rowmax)
print("diff batch vs row", np.abs(Ew - (rows@z)).max())
