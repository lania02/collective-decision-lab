import itertools, numpy as np
from scipy.optimize import linprog
from probe_lp2 import make_worlds, action_regret

# Alternative static design: two i.i.d. samples from the whole population
# (each disagreement class has prob 0.2, split equally between its two patterns;
#  observation = (pattern, Y) -> whether the dissenting judge was right, or which pattern)
# Here the observable informative bit is: class k & "dissent right" (Bernoulli r_k).

def solve_static_random(R, c, actset, m=2):
    """m iid samples drawn from whole population: sample gives (class k, bernoulli r_k).
    Outcome space: sequences of (class, bit)."""
    reg = action_regret(R, c, actset); W, A = reg.shape
    # per-sample outcome space: (k, b) with k in 0..2, b in 0..1  -> prob c * (r_k if b else 1-r_k)
    single = [(k, b) for k in range(3) for b in range(2)]
    outs = list(itertools.product(single, repeat=m))
    P = np.ones((W, len(outs)))
    for t, o in enumerate(outs):
        for (k, b) in o:
            P[:, t] *= c * (R[:, k] if b == 1 else 1 - R[:, k])
    T, nA = len(outs), A
    nvar = T * nA + 1
    cobj = np.zeros(nvar); cobj[-1] = 1
    A_ub = np.zeros((W, nvar))
    for t in range(T):
        A_ub[:, t*nA:(t+1)*nA] = P[:, t][:, None] * reg
    A_ub[:, -1] = -1
    b_ub = np.zeros(W)
    A_eq = np.zeros((T, nvar))
    for t in range(T):
        A_eq[t, t*nA:(t+1)*nA] = 1
    b_eq = np.ones(T)
    res = linprog(cobj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)]*nvar, method='highs')
    return res.x[-1], res

if __name__ == '__main__':
    for step in [0.05, 0.025]:
        R = make_worlds(step, 0.6)
        v, _ = solve_static_random(R, 0.2, 'global4', m=2)
        print(f"step={step} W={len(R)} static-random2 global4 = {v:.5f}")