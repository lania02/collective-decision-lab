# Exploratory float LP: reproduce V_seq and dump primal strategy + dual support.
# Sanity-check only; NOT a certificate. Uses scipy.
import itertools, numpy as np
from scipy.optimize import linprog

C = 0.2
FLOOR = 0.6
ACT = ['MAJ', 'J1', 'J2', 'J3']


def make_worlds(step):
    n = int(round(1 / step))
    pts = []
    for i in range(n + 1):
        for j in range(n + 1):
            for k in range(n + 1):
                r = (i * step, j * step, k * step)
                a1 = 1 - C + C * (r[0] - r[1] - r[2])
                a2 = 1 - C + C * (r[1] - r[0] - r[2])
                a3 = 1 - C + C * (r[2] - r[0] - r[1])
                if min(a1, a2, a3) >= FLOOR - 1e-12:
                    pts.append(r)
    return np.array(pts, dtype=float)


def accs(r):
    r1, r2, r3 = r
    return np.array([1 - C * (r1 + r2 + r3),
                     1 - C + C * (r1 - r2 - r3),
                     1 - C + C * (r2 - r1 - r3),
                     1 - C + C * (r3 - r1 - r2)])


def regret_matrix(R):
    A = np.array([accs(r) for r in R])
    best = A.max(axis=1)
    return best[:, None] - A


def solve_seq(R, reg):
    W, A = reg.shape
    n1, n2 = 3, 3 * 2 * 3
    n3 = 3 * 2 * 3 * 2 * A
    nvar = 1 + n1 + n2 + n3 + 1
    idx1 = lambda c1: 1 + c1
    def idx2(c1, x1, c2): return 1 + n1 + ((c1 * 2 + x1) * 3 + c2)
    def idx3(c1, x1, c2, x2, a):
        return 1 + n1 + n2 + ((((c1 * 2 + x1) * 3 + c2) * 2 + x2) * A + a)
    v_idx = nvar - 1
    eq_rows, eq_b = [], []
    row = np.zeros(nvar)
    for c1 in range(3):
        row[idx1(c1)] = 1
    eq_rows.append(row); eq_b.append(1.0)
    for c1 in range(3):
        for x1 in range(2):
            row = np.zeros(nvar); row[idx1(c1)] = -1
            for c2 in range(3):
                row[idx2(c1, x1, c2)] = 1
            eq_rows.append(row); eq_b.append(0.0)
            for c2 in range(3):
                for x2 in range(2):
                    row = np.zeros(nvar); row[idx2(c1, x1, c2)] = -1
                    for a in range(A):
                        row[idx3(c1, x1, c2, x2, a)] = 1
                    eq_rows.append(row); eq_b.append(0.0)
    A_eq = np.array(eq_rows); b_eq = np.array(eq_b)
    A_ub = np.zeros((W, nvar))
    for c1 in range(3):
        p1 = R[:, c1]
        for x1 in range(2):
            q1 = p1 if x1 == 1 else 1 - p1
            for c2 in range(3):
                p2 = R[:, c2]
                for x2 in range(2):
                    q2 = p2 if x2 == 1 else 1 - p2
                    for a in range(A):
                        A_ub[:, idx3(c1, x1, c2, x2, a)] = q1 * q2 * reg[:, a]
    A_ub[:, v_idx] = -1
    cobj = np.zeros(nvar); cobj[v_idx] = 1
    res = linprog(cobj, A_ub=A_ub, b_ub=np.zeros(W), A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0, None)] * nvar, method='highs')
    return res, n1, n2, n3, idx1, idx2, idx3, v_idx


def main():
    for step in [0.025, 0.0125]:
        R = make_worlds(step)
        reg = regret_matrix(R)
        res, n1, n2, n3, idx1, idx2, idx3, v_idx = solve_seq(R, reg)
        print(f"=== step={step} W={len(R)} v={res.x[v_idx]:.8f} status={res.status}")
        x = res.x
        # root
        root = [x[idx1(c1)] for c1 in range(3)]
        print("root z1:", np.round(root, 4))
        # nodes
        for c1 in range(3):
            for x1 in range(2):
                z2 = [x[idx2(c1, x1, c2)] for c2 in range(3)]
                s = sum(z2)
                cond = [z / s if s > 1e-9 else 0 for z in z2]
                print(f"  c1={c1} x1={x1} w={s:.3f} -> c2 probs={np.round(cond,3)}")
        # leaves: action rule per (c1,x1,c2,x2)
        for c1 in range(3):
            for x1 in range(2):
                for c2 in range(3):
                    for x2 in range(2):
                        z3 = [x[idx3(c1, x1, c2, x2, a)] for a in range(4)]
                        s = sum(z3)
                        if s < 1e-9:
                            continue
                        cond = [z / s for z in z3]
                        am = int(np.argmax(cond))
                        print(f"    leaf c1={c1} x1={x1} c2={c2} x2={x2}: "
                              f"w={s:.3f} best={ACT[am]} probs={np.round(cond,2)}")
        # dual active worlds
        lam = -res.ineqlin.marginals  # >= 0
        lam = np.clip(lam, 0, None)
        order = np.argsort(-lam)
        print("dual active:")
        for i in order[:15]:
            if lam[i] > 1e-6:
                print(f"  r=({R[i,0]:.4f},{R[i,1]:.4f},{R[i,2]:.4f}) lambda={lam[i]:.5f}")
        print()


if __name__ == '__main__':
    main()
