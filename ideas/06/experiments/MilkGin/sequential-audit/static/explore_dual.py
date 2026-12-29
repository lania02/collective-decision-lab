"""Direct dual LP: max v s.t. for all (d,o,a): sum_w lam_w P[w,o] reg[w,a] >= 0; sum lam=1."""
import itertools, numpy as np
from scipy.optimize import linprog
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from probe_lp2 import make_worlds, action_regret

def dual_lp(R, c=0.2, actset='global4'):
    reg = action_regret(R, c, actset); W, A = reg.shape
    designs = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    blocks = []
    for (k,l) in designs:
        if k == l:
            outs = [0,1,2]
            P = np.stack([(1-R[:,k])**2, 2*R[:,k]*(1-R[:,k]), R[:,k]**2], axis=1)
        else:
            outs = [(0,0),(0,1),(1,0),(1,1)]
            P = np.stack([(1-R[:,k])*(1-R[:,l]), (1-R[:,k])*R[:,l], R[:,k]*(1-R[:,l]), R[:,k]*R[:,l]], axis=1)
        blocks.append((k,l,outs,P))
    # vars: lam[W], v ; maximize v -> minimize -v
    # constraints: for each d,o,a: sum_w lam_w P[w,o] reg[w,a] >= 0  -> -... <= 0
    rows = []
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(len(outs)):
            for a in range(A):
                row = np.zeros(W+1)
                row[:W] = -P[:,oi]*reg[:,a]
                rows.append(row)
    A_ub = np.array(rows); b_ub = np.zeros(len(rows))
    A_eq = np.zeros((1, W+1)); A_eq[0,:W] = 1; b_eq = [1.0]
    cobj = np.zeros(W+1); cobj[-1] = -1
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0,None)]*W+[(None,None)], method='highs')
    lam = res.x[:W]; v = res.x[-1]
    return res, blocks, lam, v

for step in [0.025, 0.0125]:
    R = make_worlds(step, 0.6)
    res, blocks, lam, v = dual_lp(R)
    print(f"step={step} W={len(R)} dual v = {v:.6f}")
    order = np.argsort(-lam)
    for w in order[:8]:
        if lam[w] > 1e-4:
            print(f"   r={np.round(R[w],5)}  lam={lam[w]:.5f}")
