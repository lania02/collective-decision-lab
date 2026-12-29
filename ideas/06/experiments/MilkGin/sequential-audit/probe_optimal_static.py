import itertools, numpy as np
from scipy.optimize import linprog
from probe_lp2 import make_worlds, action_regret

def solve_static_optimal_design(R, c, actset):
    """Randomized design over all 2-audit designs (unordered class pairs), one sample per audit.
    Variables z[d, o, a] >= 0, with sum_a z[d,o,a] = mu_d (same for all o), sum_d mu_d = 1.
    """
    reg = action_regret(R, c, actset); W, A = reg.shape
    designs = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    blocks = []   # (d, list of (outcome, P[W]))
    for (k,l) in designs:
        if k == l:
            outs = [0,1,2]
            P = np.stack([(1-R[:,k])**2, 2*R[:,k]*(1-R[:,k]), R[:,k]**2], axis=1)
        else:
            outs = [(0,0),(0,1),(1,0),(1,1)]
            P = np.stack([(1-R[:,k])*(1-R[:,l]), (1-R[:,k])*R[:,l], R[:,k]*(1-R[:,l]), R[:,k]*R[:,l]], axis=1)
        blocks.append((k,l,outs,P))
    # index z
    idx = {}; n = 0
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(len(outs)):
            for a in range(A):
                idx[(di,oi,a)] = n; n += 1
    nvar = n + 1; v = nvar - 1
    # world constraints
    A_ub = np.zeros((W, nvar))
    for di,(k,l,outs,P) in enumerate(blocks):
        for oi in range(len(outs)):
            for a in range(A):
                A_ub[:, idx[(di,oi,a)]] = P[:, oi] * reg[:, a]
    A_ub[:, v] = -1
    b_ub = np.zeros(W)
    # consistency constraints: for each design d, sum_a z[d,o,a] equal across o; and total mu = 1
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
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0,None)]*nvar, method='highs')
    # design mixture
    if res.success:
        mu = []
        for di,(k,l,outs,P) in enumerate(blocks):
            mu.append(sum(res.x[idx[(di,0,a)]] for a in range(A)))
        return res.x[v], np.array(mu), res
    return None, None, res

if __name__ == '__main__':
    for step in [0.05, 0.025, 0.0125]:
        R = make_worlds(step, 0.6)
        val, mu, res = solve_static_optimal_design(R, 0.2, 'global4')
        print(f"step={step} W={len(R)} static-optimal-design = {val:.6f}  mu={np.round(mu,4)}")