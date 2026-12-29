# -*- coding: utf-8 -*-
"""Rigorous upper bound for the static 2-audit optimal strategy via Bernstein B&B.

Strategy (symmetric): uniform over the 3 hetero pairs {i,j}; k = third class.
  (1,0)->J_i ; (0,1)->J_j ; (1,1)-> (J_i+J_j)/2 ; (0,0)-> q*MAJ + (1-q)*J_k.
E(r) on the domain splits into 4 region cubics (argmax a in {MAJ,J1,J2,J3});
sup_box E <= max_a sup_box f_a, and sup_box f >= max of Bernstein coefficients.
"""
import heapq
from fractions import Fraction as F
import sys, os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exact_static as es

BINOM = [[0]*3 for _ in range(3)]
for n in range(3):
    for k in range(n+1):
        from math import comb
        BINOM[n][k] = comb(n, k)

def to_tensor(poly):
    """poly dict (i,j,k)->F, per-variable deg <=2 -> 3x3x3 tensor of F."""
    T = [[[F(0)]*3 for _ in range(3)] for _ in range(3)]
    for (i,j,k), v in poly.items():
        T[i][j][k] += v
    return T

def bern_on_box(T, a, b):
    """max Bernstein coefficient of poly (tensor T in r-basis) over box [a,b]."""
    # expand in t: r_d = a_d + w_d * t_d ; per-axis degree 2
    D = [[[F(0)]*3 for _ in range(3)] for _ in range(3)]
    wa = [b[0]-a[0], b[1]-a[1], b[2]-a[2]]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                v = T[i][j][k]
                if v == 0: continue
                for p in range(i+1):
                    cp = BINOM[i][p] * (a[0]**(i-p)) * (wa[0]**p)
                    for q in range(j+1):
                        cq = BINOM[j][q] * (a[1]**(j-q)) * (wa[1]**q)
                        for rr in range(k+1):
                            cr = BINOM[k][rr] * (a[2]**(k-rr)) * (wa[2]**rr)
                            D[p][q][rr] += v * cp * cq * cr
    # Bernstein transform along each axis (degree 2)
    def trans1(v0, v1, v2):
        b0 = v0
        b1 = v0 + v1/2
        b2 = v0 + v1 + v2
        return b0, b1, b2
    B1 = [[[F(0)]*3 for _ in range(3)] for _ in range(3)]
    for q in range(3):
        for r in range(3):
            x0,x1,x2 = trans1(D[0][q][r], D[1][q][r], D[2][q][r])
            B1[0][q][r]=x0; B1[1][q][r]=x1; B1[2][q][r]=x2
    B2 = [[[F(0)]*3 for _ in range(3)] for _ in range(3)]
    for p in range(3):
        for r in range(3):
            x0,x1,x2 = trans1(B1[p][0][r], B1[p][1][r], B1[p][2][r])
            B2[p][0][r]=x0; B2[p][1][r]=x1; B2[p][2][r]=x2
    B3 = [[[F(0)]*3 for _ in range(3)] for _ in range(3)]
    for p in range(3):
        for q in range(3):
            x0,x1,x2 = trans1(B2[p][q][0], B2[p][q][1], B2[p][q][2])
            B3[p][q][0]=x0; B3[p][q][1]=x1; B3[p][q][2]=x2
    return max(B3[p][q][r] for p in range(3) for q in range(3) for r in range(3))

def bound_box(Ts, a, b):
    return max(bern_on_box(T, a, b) for T in Ts)

def feasible_box(a, b):
    """False if box is entirely outside D (floor: r_i - r_j - r_l >= -1 for all i)."""
    for i in range(3):
        others = [x for x in range(3) if x != i]
        # max over box of r_i - r_j - r_l ; box wholly infeasible iff max < -1
        mx = b[i] - a[others[0]] - a[others[1]]
        if mx < -1:
            return False
    return True

def certify(Ts, target, max_boxes=400000, maxdepth=40):
    root = ((F(0),F(0),F(0)), (F(1),F(1),F(1)))
    ub0 = bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]   # -ub, depth, counter, a, b
    cnt = 1
    done = 0
    while pq:
        negub, depth, _, a, b = heapq.heappop(pq)
        ub = -negub
        if ub <= target:
            done += 1
            # all remaining have ub <= this <= target  (heap property)
            return True, cnt, depth, ub
        if not feasible_box(a, b):
            continue
        # split widest axis
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax]=lo; bb[ax]=hi
            aa=tuple(aa); bb=tuple(bb)
            if not feasible_box(aa, bb):
                continue
            u = bound_box(Ts, aa, bb)
            cnt += 1
            heapq.heappush(pq, (-u, depth+1, cnt, aa, bb))
            if cnt > max_boxes:
                return False, cnt, depth, ub
    return True, cnt, 0, None

if __name__ == '__main__':
    q = F(52203284, 100000000)
    u = F(1,2)
    polys = [es.E_poly(am, u, q) for am in range(4)]
    Ts = [to_tensor(p) for p in polys]
    # point check
    print("E at (1,0.393483155,0.393483155):", float(es.peval(polys[1], (F(1), F(393483155,10**9), F(393483155,10**9)))))
    tgt = F(957434, 10**7)   # 0.0957434
    print("target", float(tgt))
    ok, cnt, depth, ub = certify(Ts, tgt, max_boxes=200000)
    print("certified:", ok, "boxes:", cnt, "depth:", depth, "last ub:", float(ub) if ub is not None else None)


