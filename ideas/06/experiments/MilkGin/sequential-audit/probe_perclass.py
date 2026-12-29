import itertools, numpy as np
from scipy.optimize import linprog

# Variant: per-class actions: for class k choose 'dissent'(D) or 'majority'(M)
# accuracy = 0.4 + 0.2 * sum_k  [ r_k if D else 1-r_k ]
# floor: judge accuracy >= c

def accs_full(r, c=0.2):
    # returns (acc_MAJ, acc_J1..J3) for general class prob c
    r1, r2, r3 = r
    return np.array([1 - c*(r1+r2+r3),
                     1 - c + c*(r1-r2-r3),
                     1 - c + c*(r2-r1-r3),
                     1 - c + c*(r3-r1-r2)])

def worlds(step, floor, c=0.2):
    n = int(round(1/step)); pts=[]
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                r=(i*step,j*step,k*step); a=accs_full(r,c)
                if floor is None or np.all(a[1:] >= floor-1e-12):
                    pts.append(r)
    return np.array(pts)

def per_class_matrix(R):
    # 8 per-class rules: bit k = 1 -> follow dissent in class k, 0 -> majority
    W=len(R); rules=list(itertools.product((0,1),repeat=3))
    acc = np.zeros((len(rules), W))
    for i,ru in enumerate(rules):
        v = np.full(W, 0.4)
        for k in range(3):
            v += 0.2*(R[:,k] if ru[k]==1 else 1-R[:,k])
        acc[i]=v
    best = acc.max(axis=0)
    return acc, best

def minimax(L):
    S, W = L.shape
    c = np.zeros(W+1); c[-1] = -1
    A_ub = np.hstack([-L, np.ones((S,1))]); b_ub = np.zeros(S)
    A_eq = np.zeros((1, W+1)); A_eq[0,:W] = 1; b_eq = np.array([1.0])
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0,None)]*W+[(None,None)], method='highs')
    return res.x[-1], res.x[:W]

for floor in [None, 0.6, 0.65, 0.7]:
    R = worlds(0.05, floor)
    acc, best = per_class_matrix(R)
    reg = best[None,:] - acc
    # no audits: minimax over mixtures of 8 rules
    v0, lam0 = minimax(reg)
    print("per-class floor", floor, "worlds", len(R), "no-audit value %.5f" % v0)