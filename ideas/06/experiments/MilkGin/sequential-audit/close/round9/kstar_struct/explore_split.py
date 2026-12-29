# -*- coding: utf-8 -*-
"""R9 scratch: 扇区（S_k: r_k 最大）内 M/uv 偏导的 B&B 探路（Fraction，非证书）。"""
import os, sys, heapq, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R7)
sys.path.insert(0, os.path.join(ROOT, 'seq'))
import skeleton as sk  # noqa: E402
import seq_ub as ub  # noqa: E402

HQ = float(sk.HQ)


def feas_box(a, b, hmax):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > hmax + 1e-12:
            return False
    return True


def sector_box(a, b, k):
    others = [j for j in range(3) if j != k]
    return b[k] >= a[others[0]] - 1e-12 and b[k] >= a[others[1]] - 1e-12


def bnb(poly, k, hmax, target, sign=1, max_boxes=200_000):
    pd = {kk: sign * v for kk, v in sk.poly_dict(poly).items()}
    T = ub.to_tensor(pd)
    root = ((F(0),) * 3, (F(1),) * 3)
    if not feas_box(*root, hmax) or not sector_box(*root, k):
        return True, 0, target
    u0 = ub.bern_on_box(T, *root)
    if u0 <= target:
        return True, 1, u0
    pq = [(-u0, root[0], root[1])]
    cnt = 1; leaf = None
    while pq:
        neg, a, b = heapq.heappop(pq)
        u = -neg
        if not feas_box(a, b, hmax) or not sector_box(a, b, k):
            continue
        if u <= target:
            leaf = u if leaf is None else max(leaf, u)
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa, bb = list(a), list(b)
            aa[ax], bb[ax] = lo, hi
            aa, bb = tuple(aa), tuple(bb)
            if feas_box(aa, bb, hmax) and sector_box(aa, bb, k):
                u2 = ub.bern_on_box(T, aa, bb)
                cnt += 1
                if u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, aa, bb))
        if cnt > max_boxes:
            return False, cnt, leaf if leaf is not None else u0
    return True, cnt, leaf if leaf is not None else u0


Dp = [sp.diff(sk.D_SYM, sk.R[i]) for i in range(3)]

for eps in (1/100, 1/50, 1/30):
    hmax = HQ + eps
    print(f"\n=== eps={eps:.4f} hmax={hmax:.5f} ===")
    for target in (F(13, 50), F(7, 25)):
        print(f" -- target={target} ({float(target)})")
        worstM = F(0); worstuv = F(0)
        for k in range(3):
            for i in range(3):
                cu, bu, wu = bnb(Dp[i], k, hmax, target, 1)
                cl, bl, wl = bnb(Dp[i], k, hmax, target, -1)
                w = max(wu, wl)
                slot = 'M' if i == k else 'uv'
                if slot == 'M':
                    worstM = max(worstM, w)
                else:
                    worstuv = max(worstuv, w)
                print(f"  S{k} D{i} [{slot}] closed={cu and cl} boxes={bu+bl} worst={w}")
        print(f"  worst M={worstM}, worst uv={worstuv}")
