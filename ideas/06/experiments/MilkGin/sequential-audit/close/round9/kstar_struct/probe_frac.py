# -*- coding: utf-8 -*-
"""R9 scratch: Fraction Bernstein B&B 计时探针（sector + chamber B，非证书）。"""
import os, sys, heapq, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R7); sys.path.insert(0, os.path.join(ROOT, 'seq'))
import skeleton as sk  # noqa: E402
import seq_ub as ub  # noqa: E402

HQ = float(sk.HQ)
hmax = F(6453, 10000)
HALF = F(1, 2)


def feas(a, b):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > hmax:
            return False
    return True


def sector_B(a, b, k):
    o = [j for j in range(3) if j != k]
    if b[k] < HALF:  # 盒整体在 chamber A，剪枝
        return False
    return b[k] >= a[o[0]] and b[k] >= a[o[1]]


def bnb(poly, k, target, sign, max_boxes=30_000):
    pd = {kk: sign * v for kk, v in sk.poly_dict(poly).items()}
    T = ub.to_tensor(pd)
    root = ((F(0),)*3, (F(1),)*3)
    u0 = ub.bern_on_box(T, *root)
    if u0 <= target:
        return True, 1, u0
    pq = [(-u0, root[0], root[1])]
    cnt = 1; leaf = None; t0 = time.time()
    while pq:
        neg, a, b = heapq.heappop(pq); u = -neg
        if not feas(a, b) or not sector_B(a, b, k):
            continue
        if u <= target:
            leaf = u if leaf is None else max(leaf, u); continue
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i]); mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax],mid),(mid,b[ax])):
            aa, bb = list(a), list(b); aa[ax],bb[ax]=lo,hi
            if feas(aa,bb) and sector_B(tuple(aa),tuple(bb),k):
                u2 = ub.bern_on_box(T, tuple(aa), tuple(bb)); cnt += 1
                if u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, tuple(aa), tuple(bb)))
        if cnt > max_boxes:
            print(f"  BUDGET cnt={cnt} dt={time.time()-t0:.1f}s", flush=True)
            return False, cnt, leaf if leaf is not None else u0
    print(f"  closed cnt={cnt} leaf={leaf} dt={time.time()-t0:.1f}s", flush=True)
    return True, cnt, leaf if leaf is not None else u0


for i in range(3):
    Di = sp.diff(sk.D_SYM, sk.R[i])
    for k in range(3):
        if i == k: continue
        print(f"D{i} in S{k} (chamber B), target 13/50", flush=True)
        bnb(Di, k, F(13,50), 1)
        bnb(Di, k, F(13,50), -1)
