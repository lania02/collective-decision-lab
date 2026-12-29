"""Exploratory: fine-grid static LP, dump dual support + primal policy. Not a certificate."""
import itertools, numpy as np
from scipy.optimize import linprog
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from probe_lp2 import make_worlds, action_regret

def solve(R, c=0.2, actset='global4'):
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
    idx = {}; n = 0
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(len(outs)):
            for a in range(A):
                idx[(di,oi,a)] = n; n += 1
    nvar = n + 1; v = nvar - 1
    A_ub = np.zeros((W, nvar))
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(len(outs)):
            for a in range(A):
                A_ub[:, idx[(di,oi,a)]] = P[:, oi] * reg[:, a]
    A_ub[:, v] = -1
    b_ub = np.zeros(W)
    rows = []; rhs = []
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(1, len(outs)):
            row = np.zeros(nvar)
            for a in range(A):
                row[idx[(di,oi,a)]] += 1
                row[idx[(di,0,a)]] -= 1
            rows.append(row); rhs.append(0.0)
    row = np.zeros(nvar)
    for di,(k,l,outs,P) in enumerate(blocks):
        for a in range(A):
            row[idx[(di,0,a)]] += 1
    rows.append(row); rhs.append(1.0)
    A_eq = np.array(rows); b_eq = np.array(rhs)
    cobj = np.zeros(nvar); cobj[v] = 1
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0,None)]*nvar, method='highs')
    return res, blocks, idx, reg

R = make_worlds(0.0125, 0.6)
res, blocks, idx, reg = solve(R)
print("success:", res.success, "v =", res.x[-1])

mu = []
for di,(k,l,outs,P) in enumerate(blocks):
    mu.append(sum(res.x[idx[(di,0,a)]] for a in range(4)))
print("mu =", np.round(mu, 5))

# primal policy per design/outcome: action probabilities
for di,(k,l,outs,P) in enumerate(blocks):
    print(f"\ndesign {blocks[di][0]}:")
    for oi,o in enumerate(outs):
        q = np.array([res.x[idx[(di,oi,a)]] for a in range(4)])
        s = q.sum()
        if s > 1e-9:
            q = q/s
        print(f"  out {o}: p(MAJ,J1,J2,J3) = {np.round(q,4)}")

# dual: world marginals
m = res.ineqlin.marginals
print("\nmarginal min/max:", m.min(), m.max())
for sign, mm in [("raw", m), ("neg", -m)]:
    mm = np.clip(mm, 0, None); tot = mm.sum(); mm = mm/tot
    order = np.argsort(-mm)[:10]
    print(f"--- {sign} ---")
    for w in order:
        if mm[w] > 1e-4:
            print(f"  r={np.round(R[w],5)}  lam={mm[w]:.5f}  best-reg={reg[w].min():.5f}")
