# -*- coding: utf-8 -*-
"""Bernstein B&B for sequential policy: per-var degree <=3, 4x4x4 tensors (Fraction)."""
import heapq, os, sys
from fractions import Fraction as F
from math import comb
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)

D = 4  # degree <=3 per variable

def to_tensor(poly):
    T = [[[F(0)]*D for _ in range(D)] for _ in range(D)]
    for (i,j,k), v in poly.items():
        T[i][j][k] += v
    return T

def _bern_trans(v):
    d0,d1,d2,d3 = v
    return (d0, d0+d1/3, d0+2*d1/3+d2/3, d0+d1+d2+d3)

def bern_on_box(T, a, b):
    wa = [b[0]-a[0], b[1]-a[1], b[2]-a[2]]
    Dc = [[[F(0)]*D for _ in range(D)] for _ in range(D)]
    for i in range(D):
        for j in range(D):
            for k in range(D):
                v = T[i][j][k]
                if v == 0: continue
                for p in range(i+1):
                    cp = comb(i,p) * (a[0]**(i-p)) * (wa[0]**p)
                    for q in range(j+1):
                        cq = comb(j,q) * (a[1]**(j-q)) * (wa[1]**q)
                        for rr in range(k+1):
                            cr = comb(k,rr) * (a[2]**(k-rr)) * (wa[2]**rr)
                            Dc[p][q][rr] += v * cp * cq * cr
    B = [ [ [F(0)]*D for _ in range(D)] for _ in range(D)]
    for q in range(D):
        for r in range(D):
            B[0][q][r],B[1][q][r],B[2][q][r],B[3][q][r] = _bern_trans([Dc[0][q][r],Dc[1][q][r],Dc[2][q][r],Dc[3][q][r]])
    B2 = [ [ [F(0)]*D for _ in range(D)] for _ in range(D)]
    for p in range(D):
        for r in range(D):
            B2[p][0][r],B2[p][1][r],B2[p][2][r],B2[p][3][r] = _bern_trans([B[p][0][r],B[p][1][r],B[p][2][r],B[p][3][r]])
    B3 = [ [ [F(0)]*D for _ in range(D)] for _ in range(D)]
    for p in range(D):
        for q in range(D):
            B3[p][q][0],B3[p][q][1],B3[p][q][2],B3[p][q][3] = _bern_trans([B2[p][q][0],B2[p][q][1],B2[p][q][2],B2[p][q][3]])
    return max(B3[p][q][r] for p in range(D) for q in range(D) for r in range(D))

def bound_box(Ts, a, b):
    return max(bern_on_box(T, a, b) for T in Ts)

def feasible_box(a, b):
    for i in range(3):
        others = [x for x in range(3) if x != i]
        mx = b[i] - a[others[0]] - a[others[1]]
        if mx < -1:
            return False
    return True

def certify(Ts, target, max_boxes=400000, maxdepth=40):
    root = ((F(0),F(0),F(0)), (F(1),F(1),F(1)))
    ub0 = bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1; leaf_worst = F(0)
    while pq:
        negub, depth, _, a, b = heapq.heappop(pq)
        ub = -negub
        if ub <= target:
            leaf_worst = max(leaf_worst, ub)
            return True, cnt, depth, leaf_worst
        if not feasible_box(a, b):
            continue
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax]=lo; bb[ax]=hi
            aa=tuple(aa); bb=tuple(bb)
            if not feasible_box(aa, bb): continue
            u = bound_box(Ts, aa, bb)
            cnt += 1
            if u <= target:
                leaf_worst = max(leaf_worst, u)
            else:
                heapq.heappush(pq, (-u, depth+1, cnt, aa, bb))
            if cnt > max_boxes:
                return False, cnt, depth, leaf_worst
    return True, cnt, 0, leaf_worst
