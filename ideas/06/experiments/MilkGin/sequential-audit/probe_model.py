import itertools, numpy as np

# quick numeric probe of model (A): 3 judges, 3 dissent classes each prob .2, consensus .4
# world r=(r1,r2,r3): rk = P(dissent judge correct | class k)
# acc_i = .8 + .2 (r_i - r_j - r_l); acc_MAJ = 1 - .2 sum r
def accs(r):
    r1, r2, r3 = r
    a = [1 - 0.2*(r1+r2+r3), 0.8 + 0.2*(r1-r2-r3), 0.8 + 0.2*(r2-r1-r3), 0.8 + 0.2*(r3-r1-r2)]
    return np.array(a)

def grid(step=0.05):
    n = int(round(1/step))
    pts = []
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                r = (i*step, j*step, k*step)
                a = accs(r)
                if np.all(a[1:] >= 0.6 - 1e-12):
                    pts.append(r)
    return np.array(pts)

R = grid(0.05)
print("worlds:", len(R))
A = np.array([accs(r) for r in R])  # (W,4): 0=MAJ,1,2,3
bestA = A.max(axis=1)
reg = bestA[:, None] - A  # regret of action a at world w
print("max best acc", bestA.max(), "min best acc", bestA.min())

def design_value(design):
    """design: tuple of class indices (0-based) of length m. return (value, argmin rule)"""
    m = len(design)
    # outcomes: m-bit tuple (ordered)
    outs = list(itertools.product((0, 1), repeat=m))
    # probability of each outcome for each world
    P = np.ones((len(R), len(outs)))
    for t, o in enumerate(outs):
        for j, cls in enumerate(design):
            P[:, t] *= (R[:, cls] if o[j] == 1 else 1 - R[:, cls])
    # enumerate deterministic rules: action tuple for each outcome
    best_v = 1e9
    best_rule = None
    for rule in itertools.product(range(4), repeat=len(outs)):
        # expected regret for each world: sum_t P[w,t] * reg[w, rule[t]]
        val = np.einsum('wt,wt->w', P, reg[:, list(rule)])
        v = val.max()
        if v < best_v - 1e-12:
            best_v, best_rule = v, rule
    return best_v, best_rule

for d in [(0,0), (0,1)]:
    v, rule = design_value(d)
    print("static design", d, "value=%.6f" % v, "rule", rule)