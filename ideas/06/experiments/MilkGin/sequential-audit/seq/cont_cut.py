import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Continue cutting-plane LP for sequential minimax value; converge gap, save dual support."""
import numpy as np, sys, time, json
from scipy.optimize import linprog, minimize
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import cutplane_seq as cp

BASE = _os.path.join(_ROOT, "seq")
W = np.load(BASE + r"\cutplane_W.npy")
z = np.load(BASE + r"\cutplane_z.npy")
print("loaded W", W.shape, flush=True)

GRID = cp.grid_all(72)
print("eval grid", len(GRID), flush=True)
cons = [{'type': 'ineq',
         'fun': lambda r: 0.8 + 0.2*(min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1])) - 0.6}]

z_out = z
for it in range(40):
    rows = np.zeros((len(W), cp.NV))
    reg = cp.reg_vec(W)
    for i in range(len(W)):
        rows[i] = cp.world_row(W[i], reg[i])
    cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
    res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
                  bounds=[(0, None)]*cp.NV, method='highs')
    z_out = res.x; t = res.fun
    vals = cp.batch_E(z_out, GRID)
    idx = vals.argmax(); s = vals[idx]; pt = GRID[idx]
    for si in np.argsort(-vals)[:20]:
        try:
            r2 = minimize(lambda r: -cp.batch_E(z_out, r.reshape(1, 3))[0], GRID[si],
                          method='SLSQP', bounds=[(0, 1)]*3, constraints=cons,
                          options=dict(ftol=1e-15, maxiter=300))
            if -r2.fun > s + 1e-15:
                s = -r2.fun; pt = r2.x
        except Exception:
            continue
    print(f"iter {it}: LP={t:.9f} sup={s:.9f} gap={s-t:.2e} pt={np.round(pt,5)} W={len(W)}", flush=True)
    if s - t < 1e-9:
        break
    W = np.vstack([W, pt.reshape(1, 3)])

# final solve to expose duals
rows = np.zeros((len(W), cp.NV)); reg = cp.reg_vec(W)
for i in range(len(W)): rows[i] = cp.world_row(W[i], reg[i])
cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ, b_eq=cp.BEQ,
              bounds=[(0, None)]*cp.NV, method='highs')
z_out = res.x
margin = np.asarray(res.ineqlin.marginals)
print("marginals dtype", type(margin), flush=True)
tight = [(i, float(margin[i]), W[i].tolist()) for i in range(len(W)) if margin[i] > 1e-6]
print("n tight", len(tight), flush=True)
for i, m, w in tight:
    print(f"  dual={m:.6f} world={np.round(w,5)}", flush=True)
np.save(BASE + r"\cutplane_z.npy", z_out)
np.save(BASE + r"\cutplane_W.npy", W)
json.dump({"lp": float(res.fun), "tight": [{"dual": m, "world": w} for _, m, w in tight]},
          open(BASE + r"\cutplane_dual.json", "w"), indent=1)
print("done value", res.fun, flush=True)
