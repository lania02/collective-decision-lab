# -*- coding: utf-8 -*-
"""Exact (Fraction) evaluation of sup_r E_sigma(r) for a symmetric static 2-audit strategy.

Strategy: pick a uniformly random unordered pair {i,j} of the 3 divergence classes (each 1/3),
audit class i and class j (independent Bernoulli(r_k) samples), then act:
  (x_i,x_j)=(1,0) -> J_i ; (0,1) -> J_j ; (1,1) -> u*J_i+(1-u)*J_j ; (0,0) -> v*MAJ+(1-v)*J_k.
Domain: r in [0,1]^3, floor acc_i(r) >= 3/5 (c=1/5), i.e. r_i - r_j - r_l >= -1.
E(r) is symmetric in (r1,r2,r3), so restrict to chamber r1>=r2>=r3; then argmax is
  J1 if r1 >= 1/2, else MAJ.
Max of the quadratic E over each polyhedral region is attained at a KKT point; since E is
quadratic and constraints linear, every KKT point is the solution of a rational linear system.
"""
import sys
from fractions import Fraction as F
from itertools import combinations

C = F(1, 5)

def lin(coeffs):
    """linear polynomial coeffs=(c0,c1,c2,c3) -> dict {(i,j,k):F}"""
    d = {}
    for key, c in zip([(0,0,0),(1,0,0),(0,1,0),(0,0,1)], coeffs):
        if c: d[key] = F(c)
    return d

def padd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, F(0)) + v
        if r[k] == 0: del r[k]
    return r

def pscale(a, s):
    s = F(s)
    if s == 0: return {}
    return {k: v*s for k, v in a.items()}

def pmul(a, b):
    r = {}
    for k1, v1 in a.items():
        for k2, v2 in b.items():
            k = (k1[0]+k2[0], k1[1]+k2[1], k1[2]+k2[2])
            r[k] = r.get(k, F(0)) + v1*v2
    return {k: v for k, v in r.items() if v != 0}

def peval(a, r):
    s = F(0)
    for (i,j,k), v in a.items():
        s += v * r[0]**i * r[1]**j * r[2]**k
    return s

# linear forms for acc_a, a=0(MAJ),1,2,3
def acc_lin(a):
    if a == 0:  # 1 - c*(r1+r2+r3)
        return lin([1, -C, -C, -C])
    # 1-c + c*(r_i - r_j - r_l)
    idx = [i for i in range(3) if i != a-1]
    out = [1-C, F(0), F(0), F(0)]
    out[1+(a-1)] += C
    for jj in idx:
        out[1+jj] -= C
    return lin(out)

ACC = [acc_lin(a) for a in range(4)]

def regret_poly(argmax):
    return [padd(ACC[argmax], pscale(ACC[a], -1)) for a in range(4)]

def E_poly(argmax, u, v):
    """E(r) = (1/3) sum_{pairs} [...] with the regret vector for region argmax."""
    R = regret_poly(argmax)
    u = F(u); v = F(v)
    total = {}
    pairs = [(0,1,2),(0,2,1),(1,2,0)]  # (i,j,k)
    for (i,j,k) in pairs:
        xi = lin([0,1,0,0]) if i==0 else (lin([0,0,1,0]) if i==1 else lin([0,0,0,1]))
        xj = lin([0,1,0,0]) if j==0 else (lin([0,0,1,0]) if j==1 else lin([0,0,0,1]))
        one_m_xi = padd(lin([1,0,0,0]), pscale(xi, -1))
        one_m_xj = padd(lin([1,0,0,0]), pscale(xj, -1))
        p00 = pmul(one_m_xi, one_m_xj); p01 = pmul(one_m_xi, xj)
        p10 = pmul(xi, one_m_xj); p11 = pmul(xi, xj)
        act00 = padd(pscale(R[0], v), pscale(R[1+k], 1-v))
        act11 = padd(pscale(R[1+i], u), pscale(R[1+j], 1-u))
        term = padd(padd(pmul(p00, act00), pmul(p01, R[1+j])),
                    padd(pmul(p10, R[1+i]), pmul(p11, act11)))
        total = padd(total, term)
    return pscale(total, F(1,3))

# ---- linear algebra over Fraction ----
def solve_linear(A, b):
    """Return one solution (particular) or None if inconsistent; plus nullspace basis."""
    n = len(A); m = len(A[0]) if n else 0
    M = [ [F(x) for x in row] + [F(bi)] for row, bi in zip(A, b) ]
    piv_cols = []
    r = 0
    for c in range(m):
        piv = None
        for rr in range(r, n):
            if M[rr][c] != 0: piv = rr; break
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x/pv for x in M[r]]
        for rr in range(n):
            if rr != r and M[rr][c] != 0:
                fac = M[rr][c]
                M[rr] = [a - fac*bb for a, bb in zip(M[rr], M[r])]
        piv_cols.append(c); r += 1
        if r == n: break
    for rr in range(r, n):
        if all(x == 0 for x in M[rr][:m]) and M[rr][m] != 0: return None, None
    free = [c for c in range(m) if c not in piv_cols]
    x0 = [F(0)]*m
    for i, c in enumerate(piv_cols): x0[c] = M[i][m]
    basis = []
    for fc in free:
        v = [F(0)]*m; v[fc] = F(1)
        for i, c in enumerate(piv_cols): v[c] = -M[i][fc]
        basis.append(v)
    return x0, basis

def grad(poly):
    """partial derivatives as polynomials"""
    out = []
    for t in range(3):
        d = {}
        for k, v in poly.items():
            if k[t] > 0:
                kk = list(k); kk[t] -= 1
                d[tuple(kk)] = v * k[t]
        out.append(d)
    return out

def constraints_region(kind):
    """return list of (coeffs tuple for linear g, const) with g(r) <= 0, plus names"""
    # c0 + c1 r1 + c2 r2 + c3 r3 <= 0
    cons = [
        ((0,-1,1,0), 'r2<=r1'),
        ((0,0,-1,1), 'r3<=r2'),
        ((0,0,0,-1), 'r3>=0'),
        ((0,-1,0,0), 'r1>=0'),
        ((-1,1,0,0), 'r1<=1'),   # r1-1<=0
        ((-1,1,1,-1), 'floor: r1+r2-r3<=1'),
    ]
    if kind == 'J1':   # r1 >= 1/2
        cons.append(((F(-1,2),1,0,0), 'r1>=1/2'))
    else:              # MAJ: r1 <= 1/2
        cons.append(((F(-1,2),1,0,0), 'r1<=1/2'))
    return cons

def kkt_candidates(fpoly, cons):
    """enumerate active sets; return list of feasible rational points"""
    grads = [lin(c) for c, _ in cons]
    fg = grad(fpoly)
    m = len(cons)
    pts = []
    for sz in range(0, m+1):
        for S in combinations(range(m), sz):
            k = sz
            # unknowns: r1,r2,r3, lam_1..lam_k   (total 3+k)
            A = []; b = []
            # 3 stationarity equations: d f/d r_t - sum_i lam_i d g_i/d r_t = 0
            for t in range(3):
                row = [F(0)]*(3+k)
                # coefficient of r's: coefficients of df/dr_t (linear form)
                for key, val in fg[t].items():
                    if key == (0,0,0): b.append(-val) if False else None
                # df/dr_t = const + lin; move const to RHS
                const = fg[t].get((0,0,0), F(0))
                A.append([F(0)]*(3+k)); b.append(-const)
                for key, val in fg[t].items():
                    if key != (0,0,0):
                        A[-1][key.index(1)] = val   # assumes monomial (1,0,0) etc -> index
                for ii, s in enumerate(S):
                    for key, val in grads[s].items():
                        if key != (0,0,0):
                            A[-1][key.index(1)] -= val
            # constraint equations g_i(r)=0
            for s in S:
                c, name = cons[s]
                row = [F(0)]*(3+k)
                for idx in range(3): row[idx] = F(c[idx+1])
                row[3 + S.index(s)] = F(0)
                A.append(row); b.append(F(-c[0]))
            if k == 0:
                pass
            x0, basis = solve_linear(A, b)
            if x0 is None: continue
            if x0 is None: continue
            # enumerate nullspace: if basis nonempty, sample boundary points along nullspace
            if not basis:
                r = x0[:3]
                if all(F(c[0]) + c[1]*r[0] + c[2]*r[1] + c[3]*r[2] <= 0 for c, _ in cons):
                    pts.append(tuple(r))
            else:
                # 1D or 2D families: sample via solving vertex positions along basis directions
                # include x0 itself if feasible, and points obtained by moving along basis until a constraint hits
                def feas(r): return all(F(c[0])+c[1]*r[0]+c[2]*r[1]+c[3]*r[2] <= 0 for c,_ in cons)
                if feas(x0[:3]): pts.append(tuple(x0[:3]))
                for v in basis:
                    # step t such that constraints tight
                    lo = None
                    # move both directions
                    for sgn in (1, -1):
                        # find min over constraints of slack -> t
                        tmin = None
                        for c, _ in cons:
                            val = F(c[0]) + c[1]*x0[0] + c[2]*x0[1] + c[3]*x0[2]
                            dirv = c[1]*v[0] + c[2]*v[1] + c[3]*v[2]
                            if dirv > 0:
                                tt = (-val)/dirv
                                if tt >= 0 and (tmin is None or tt < tmin): tmin = tt
                        if tmin is not None:
                            r = [x0[i] + sgn*tmin*v[i] for i in range(3)]
                            if feas(r): pts.append(tuple(r))
    # dedupe
    return list(set(pts))

def sup_over_region(fpoly, kind):
    cons = constraints_region(kind)
    pts = kkt_candidates(fpoly, cons)
    if not pts: return None, None
    best = None; arg = None
    for r in pts:
        v = peval(fpoly, r)
        if best is None or v > best: best, arg = v, r
    return best, arg

def sup_strategy(u, v):
    out = {}
    for kind, am in (('J1', 1), ('MAJ', 0)):
        f = E_poly(am, u, v)
        out[kind] = sup_over_region(f, kind)
    best = max(out.values(), key=lambda z: z[0])
    return best, out

if __name__ == '__main__':
    u = F(1,2); v = F(53,100)
    best, parts = sup_strategy(u, v)
    print("u=1/2 v=53/100: sup =", best[0], float(best[0]), "at", best[1])
    for k, val in parts.items():
        print("  region", k, val[0], float(val[0]), val[1])