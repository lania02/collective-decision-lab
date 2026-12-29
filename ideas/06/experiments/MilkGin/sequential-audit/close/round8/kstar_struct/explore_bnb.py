# -*- coding: utf-8 -*-
"""R8 scratch：Float Bernstein B&B 探针，看收紧速度与盒数。"""
import os, sys, heapq, time, math
import numpy as np
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R7); sys.path.insert(0, os.path.join(ROOT, 'seq'))
import skeleton as sk  # noqa: E402

hmax = float(sk.HQ) + 1 / 100

# 多项式系数 dict -> 4x4x4 float tensor
def to_tensor(pd):
    T = np.zeros((4, 4, 4))
    for (i, j, k), v in pd.items():
        T[i, j, k] = float(v)
    return T

def bern_box(T, a, b):
    wa = [b[0]-a[0], b[1]-a[1], b[2]-a[2]]
    Dc = np.zeros((4, 4, 4))
    for i in range(4):
        for j in range(4):
            for k in range(4):
                v = T[i, j, k]
                if v == 0: continue
                for p in range(i+1):
                    cp = math.comb(i, p) * a[0]**(i-p) * wa[0]**p
                    for q in range(j+1):
                        cq = math.comb(j, q) * a[1]**(j-q) * wa[1]**q
                        for rr in range(k+1):
                            cr = math.comb(k, rr) * a[2]**(k-rr) * wa[2]**rr
                            Dc[p, q, rr] += v * cp * cq * cr
    def trans(v):
        d0,d1,d2,d3 = v
        return [d0, d0+d1/3, d0+2*d1/3+d2/3, d0+d1+d2+d3]
    B = np.zeros_like(Dc)
    for q in range(4):
        for r in range(4):
            B[0:4, q, r] = trans(Dc[0:4, q, r])
    B2 = np.zeros_like(B)
    for p in range(4):
        for r in range(4):
            B2[p, 0:4, r] = trans(B[p, 0:4, r])
    B3 = np.zeros_like(B2)
    for p in range(4):
        for q in range(4):
            B3[p, q, 0:4] = trans(B2[p, q, 0:4])
    return B3.max(), B3.min()

def feas(a, b):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > hmax + 1e-12:
            return False
    return True

def bnb(T, max_boxes=20000, target=None):
    root = ((0.,)*3, (1.,)*3)
    u0, _ = bern_box(T, *root)
    pq = [(-u0, root[0], root[1])]
    cnt = 1; leaf = None
    while pq:
        neg, a, b = heapq.heappop(pq)
        u = -neg
        if not feas(a, b): continue
        if target is not None and u <= target:
            leaf = u if leaf is None else max(leaf, u); continue
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa, bb = list(a), list(b); aa[ax], bb[ax] = lo, hi
            if feas(aa, bb):
                u2, _ = bern_box(T, tuple(aa), tuple(bb))
                if target is not None and u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, tuple(aa), tuple(bb)))
        cnt += 2
        if cnt > max_boxes: break
    return cnt, leaf, u0

Dpd = sk.poly_dict(sk.D_SYM)
TD = to_tensor(Dpd)
Tn = to_tensor({k: -v for k, v in Dpd.items()})
t0 = time.time()
for tgt in [0.12, 0.10, 0.098, 0.097]:
    cnt, leaf, u0 = bnb(TD, 200000, target=tgt)
    print(f"D_U target={tgt} closed_leaf={leaf} cnt={cnt} dt={time.time()-t0:.1f}")
Di = sk.sp.diff(sk.D_SYM, sk.R[0])
pdi = sk.poly_dict(Di)
Ti = to_tensor(pdi); Tin = to_tensor({k: -v for k, v in pdi.items()})
for tgt in [0.6, 0.55, 0.53]:
    cnt, leaf, _ = bnb(Ti, 200000, target=tgt)
    print(f"D_i upper target={tgt} leaf={leaf} cnt={cnt} dt={time.time()-t0:.1f}")
for tgt in [0.55, 0.53]:
    cnt, leaf, _ = bnb(Tin, 200000, target=tgt)
    print(f"−D_i upper target={tgt} leaf={leaf} cnt={cnt} dt={time.time()-t0:.1f}")
