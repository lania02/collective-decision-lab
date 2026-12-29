import itertools, numpy as np
from scipy.optimize import linprog
from probe_lp2 import make_worlds, action_regret

def solve_design_probs(R, c, actset, sample_probs):
    """general: m audits, each audit j has a distribution over (class, bit) outcomes given world.
    sample_probs: list of arrays of shape (W, K) giving P(sample = (k,1)) = probs[:,k], and P(k,0)=c - that
    We'll define each audit as a list of (class_index or None, weight) mixture: sample class k with weight.
    Simplify: audit specified by vector p_cls (K,) summing to 1: draw class k w.p. p_cls[k] (independent of world),
    then observe bit ~ Bern(r_k). Then outcome = (k, bit).
    """
    reg = action_regret(R, c, actset); W, A = reg.shape
    K = 3
    outs = [(k, b) for k in range(K) for b in range(2)]
    # single outcome prob per world: sum over audits is product; handle m=2 with given p_cls list
    P = np.ones((W, len(outs) * len(outs)))
    T = len(outs) * len(outs)
    for i, o1 in enumerate(outs):
        for j, o2 in enumerate(outs):
            t = i * len(outs) + j
            w1 = np.array([sample_probs[0][o1[0]] * (R[:, o1[0]] if o1[1] == 1 else 1 - R[:, o1[0]])])
            w2 = np.array([sample_probs[1][o2[0]] * (R[:, o2[0]] if o2[1] == 1 else 1 - R[:, o2[0]])])
            P[:, t] = (sample_probs[0][o1[0]] * (R[:, o1[0]] if o1[1] == 1 else 1 - R[:, o1[0]])) * \
                      (sample_probs[1][o2[0]] * (R[:, o2[0]] if o2[1] == 1 else 1 - R[:, o2[0]]))
    nvar = T * A + 1
    cobj = np.zeros(nvar); cobj[-1] = 1
    A_ub = np.zeros((W, nvar))
    for t in range(T):
        A_ub[:, t*A:(t+1)*A] = P[:, t][:, None] * reg
    A_ub[:, -1] = -1
    b_ub = np.zeros(W)
    A_eq = np.zeros((T, nvar))
    for t in range(T):
        A_eq[t, t*A:(t+1)*A] = 1
    b_eq = np.ones(T)
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)]*nvar, method='highs')
    return res.x[-1]

if __name__ == '__main__':
    R = make_worlds(0.05, 0.6)
    tgt = [1, 0, 0]; rnd = [1/3, 1/3, 1/3]
    print("class1 + class2:", solve_design_probs(R, 0.2, 'global4', [tgt, [0,1,0]]))
    print("class1 + random:", solve_design_probs(R, 0.2, 'global4', [tgt, rnd]))
    print("random + class1:", solve_design_probs(R, 0.2, 'global4', [rnd, tgt]))
    print("random + random:", solve_design_probs(R, 0.2, 'global4', [rnd, rnd]))