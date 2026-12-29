import itertools, numpy as np
from scipy.optimize import linprog

def accs(r):
    r1, r2, r3 = r
    return np.array([1 - 0.2*(r1+r2+r3), 0.8 + 0.2*(r1-r2-r3), 0.8 + 0.2*(r2-r1-r3), 0.8 + 0.2*(r3-r1-r2)])

def grid(step, floor, actset):
    n = int(round(1/step)); pts=[]
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                r=(i*step,j*step,k*step); a=accs(r)
                if floor is None or np.all(a[1:] >= floor-1e-12):
                    pts.append(r)
    return np.array(pts)

def minimax(L):
    S, W = L.shape
    c = np.zeros(W+1); c[-1] = -1
    A_ub = np.hstack([-L, np.ones((S,1))]); b_ub = np.zeros(S)
    A_eq = np.zeros((1, W+1)); A_eq[0,:W] = 1; b_eq = np.array([1.0])
    bounds = [(0,None)]*W + [(None,None)]
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method='highs')
    return res.x[-1], res.x[:W]

def run(floor, actset=(0,1,2,3), step=0.05, designs=((0,0),(0,1))):
    R = grid(step, floor, actset)
    if len(R)==0: return None
    A = np.array([accs(r) for r in R])[:, list(actset)]
    best = A.max(axis=1); reg = best[:,None]-A
    out={}
    for design in designs:
        outs = list(itertools.product((0,1), repeat=2))
        P = np.ones((len(R), len(outs)))
        for t,o in enumerate(outs):
            for j,cc in enumerate(design):
                P[:,t] *= (R[:,cc] if o[j]==1 else 1-R[:,cc])
        rules = list(itertools.product(range(len(actset)), repeat=4))
        L = np.empty((len(rules), len(R)))
        for i,rule in enumerate(rules):
            L[i] = np.einsum('wt,wt->w', P, reg[:, list(rule)])
        v, lam = minimax(L)
        out[design]=v
    return len(R), out

for floor in [None, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8]:
    res = run(floor, step=0.05)
    print("floor", floor, "worlds", res[0], {str(k): round(v,5) for k,v in res[1].items()})
print()
for floor in [0.6, 0.7]:
    res = run(floor, actset=(1,2,3), step=0.05)
    print("noMAJ floor", floor, "worlds", res[0], {str(k): round(v,5) for k,v in res[1].items()})