import itertools, numpy as np
from scipy.optimize import linprog

# General LP solver for static / sequential audit design, symmetric r=(r1,r2,r3) model.
# class prob c per class (3 classes), consensus prob 1-3c (always correct for all actions).
# judge acc_i = 1 - c + c*(r_i - r_j - r_l);  MAJ acc = 1 - c*sum r.

def make_worlds(step, floor, c=0.2):
    n = int(round(1/step)); pts=[]
    for i in range(n+1):
        for j in range(n+1):
            for k in range(n+1):
                r=(i*step,j*step,k*step)
                a1 = 1 - c + c*(r[0]-r[1]-r[2]); a2 = 1 - c + c*(r[1]-r[0]-r[2]); a3 = 1 - c + c*(r[2]-r[0]-r[1])
                if floor is None or min(a1,a2,a3) >= floor-1e-12:
                    pts.append(r)
    return np.array(pts)

def action_regret(R, c, actset):
    """returns regret matrix (W, A)"""
    W=len(R); r1,r2,r3 = R[:,0],R[:,1],R[:,2]
    dev = [1-c*(r1+r2+r3), 1-c+c*(r1-r2-r3), 1-c+c*(r2-r1-r3), 1-c+c*(r3-r1-r2)]
    if actset == 'global4':
        acc = np.stack(dev, axis=1)
    elif actset == 'judges3':
        acc = np.stack(dev[1:], axis=1)
    elif actset == 'perclass':
        rules = list(itertools.product((0,1),repeat=3)); acc=np.zeros((W,8))
        for i,ru in enumerate(rules):
            acc[:,i] = (1-3*c) + c*sum((R[:,k] if ru[k] else 1-R[:,k]) for k in range(3))
    best = acc.max(axis=1)
    return best[:,None]-acc

def solve_static(R, c, actset, design):
    reg = action_regret(R, c, actset); W, A = reg.shape
    outs = list(itertools.product((0,1), repeat=len(design)))
    P = np.ones((W, len(outs)))
    for t,o in enumerate(outs):
        for j,cc in enumerate(design):
            P[:,t] *= (R[:,cc] if o[j]==1 else 1-R[:,cc])
    T, nA = len(outs), A
    # vars: q[t,a] (T*A), v  -> minimize v
    nvar = T*nA + 1
    cobj = np.zeros(nvar); cobj[-1] = 1
    # world constraints: sum_t P[w,t] sum_a q[t,a] reg[w,a] <= v
    A_ub = np.zeros((W, nvar))
    for t in range(T):
        A_ub[:, t*nA:(t+1)*nA] = P[:, t][:,None]*reg
    A_ub[:, -1] = -1
    b_ub = np.zeros(W)
    # normalisation: sum_a q[t,a] = 1
    A_eq = np.zeros((T, nvar))
    for t in range(T):
        A_eq[t, t*nA:(t+1)*nA] = 1
    b_eq = np.ones(T)
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0,None)]*nvar, method='highs')
    return res.x[-1], res

def solve_static_mixed_design(R, c, actset):
    """allow randomizing over which design (0,0),(0,1) : equivalent to action includes design choice"""
    # just take min over designs (symmetry: mixing gives no better since value is convex in... check by LP too)
    return None

def solve_seq(R, c, actset):
    """decision tree: c1 in {0,1,2}; observe x1; choose c2 in {0,1,2}; observe x2; choose action."""
    reg = action_regret(R, c, actset); W, A = reg.shape
    # sequences
    # z1[c1]; z2[c1,x1,c2]; z3[c1,x1,c2,x2,a]
    n1 = 3
    n2 = 3*2*3
    n3 = 3*2*3*2*A
    nvar = 1 + n1 + n2 + n3 + 1  # +1 for v
    idx1 = lambda c1: 1 + c1
    def idx2(c1,x1,c2): return 1 + n1 + ((c1*2 + x1)*3 + c2)
    def idx3(c1,x1,c2,x2,a): return 1 + n1 + n2 + ((((c1*2+x1)*3 + c2)*2 + x2)*A + a)
    v_idx = nvar - 1
    eq_rows=[]; eq_b=[]
    # root: sum_c1 z1 = 1
    row = np.zeros(nvar)
    for c1 in range(3): row[idx1(c1)] = 1
    eq_rows.append(row); eq_b.append(1.0)
    for c1 in range(3):
        for x1 in range(2):
            row = np.zeros(nvar); row[idx1(c1)] = -1
            for c2 in range(3): row[idx2(c1,x1,c2)] = 1
            eq_rows.append(row); eq_b.append(0.0)
            for c2 in range(3):
                for x2 in range(2):
                    row = np.zeros(nvar); row[idx2(c1,x1,c2)] = -1
                    for a in range(A): row[idx3(c1,x1,c2,x2,a)] = 1
                    eq_rows.append(row); eq_b.append(0.0)
    A_eq = np.array(eq_rows); b_eq=np.array(eq_b)
    # world constraints
    A_ub = np.zeros((W, nvar))
    for c1 in range(3):
        p1 = R[:,c1]
        for x1 in range(2):
            q1 = p1 if x1==1 else 1-p1
            for c2 in range(3):
                p2 = R[:,c2]
                for x2 in range(2):
                    q2 = p2 if x2==1 else 1-p2
                    for a in range(A):
                        A_ub[:, idx3(c1,x1,c2,x2,a)] = q1*q2*reg[:,a]
    A_ub[:, v_idx] = -1
    b_ub = np.zeros(W)
    cobj = np.zeros(nvar); cobj[v_idx] = 1
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0,None)]*nvar, method='highs')
    return res.x[-1], res

if __name__ == '__main__':
    for actset in ['global4','judges3','perclass']:
        for floor in [None, 0.6, 0.65]:
            R = make_worlds(0.05, floor)
            v00,_ = solve_static(R, 0.2, actset, (0,0))
            v01,_ = solve_static(R, 0.2, actset, (0,1))
            vs,_ = solve_seq(R, 0.2, actset)
            print(f"{actset:9s} floor={floor} W={len(R):5d} static(0,0)={v00:.5f} static(0,1)={v01:.5f} seq={vs:.5f}")