import itertools, numpy as np
from scipy.optimize import linprog

def accs(r):
    r1, r2, r3 = r
    return np.array([1 - 0.2*(r1+r2+r3), 0.8 + 0.2*(r1-r2-r3), 0.8 + 0.2*(r2-r1-r3), 0.8 + 0.2*(r3-r1-r2)])

def grid(step):
    n = int(round(1/step)); pts=[]
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                r=(i*step,j*step,k*step); a=accs(r)
                if np.all(a[1:] >= 0.6-1e-12): pts.append(r)
    return np.array(pts)

R = grid(0.05)
A = np.array([accs(r) for r in R])
best = A.max(axis=1)
reg = best[:,None] - A
W = len(R)
print("worlds", W)

def strat_matrix(design):
    # strategies: (choice of design when needed, actions)
    outs = list(itertools.product((0,1), repeat=len(design)))
    P = np.ones((W, len(outs)))
    for t,o in enumerate(outs):
        for j,c in enumerate(design):
            P[:,t] *= (R[:,c] if o[j]==1 else 1-R[:,c])
    rules = list(itertools.product(range(4), repeat=len(outs)))
    L = np.empty((len(rules), W))
    for i,rule in enumerate(rules):
        L[i] = np.einsum('wt,wt->w', P, reg[:, list(rule)])
    return rules, L

def minimax(L):
    S, W = L.shape
    # max_{lam} v  s.t.  lam>=0, sum lam=1, L^T lam >= v   (dual: row player over worlds)
    # variables x = [lam(W), v]; minimize -v
    c = np.zeros(W+1); c[-1] = -1
    A_ub = np.hstack([-L, np.ones((S,1))])   # -L[s,:]·lam + v <= 0  ->  v <= sum_w lam_w L[s,w]
    b_ub = np.zeros(S)
    A_eq = np.zeros((1, W+1)); A_eq[0,:W] = 1
    b_eq = np.array([1.0])
    bounds = [(0,None)]*W + [(None,None)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    return res.x[-1], res.x[:W], res

for d in [(0,0),(0,1)]:
    rules, L = strat_matrix(d)
    v, lam, res = minimax(L)
    print("static design", d, "minimax=%.6f" % v, "status", res.status)
    # show mixture of rules: from primal? get primal via linprog duals -> skip; show worlds with mass
    idx = np.argsort(-lam)[:8]
    print("  active worlds:", [(tuple(np.round(R[i],2)), round(lam[i],3)) for i in idx if lam[i]>1e-6])