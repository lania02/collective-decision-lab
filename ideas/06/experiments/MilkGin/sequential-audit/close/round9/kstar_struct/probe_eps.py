# -*- coding: utf-8 -*-
"""R9 scratch: 三个 ε0 下 uv/M 槽 B&B 闭合并记录叶子界（Fraction，非证书）。"""
import os, sys, heapq, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R7); sys.path.insert(0, os.path.join(ROOT, 'seq'))
import skeleton as sk  # noqa: E402
import seq_ub as ub  # noqa: E402

HALF = F(1, 2)
Dp = [sp.diff(sk.D_SYM, sk.R[i]) for i in range(3)]
Dpd = sk.poly_dict(sk.D_SYM)


def make_bnb(hmax):
    def feas(a, b):
        for i in range(3):
            j, l = [k for k in range(3) if k != i]
            if a[j] + a[l] - b[i] > hmax:
                return False
        return True

    def sector_B(a, b, k):
        o = [j for j in range(3) if j != k]
        if b[k] < HALF:
            return False
        return b[k] >= a[o[0]] and b[k] >= a[o[1]]

    def bnb(poly, k, target, sign, max_boxes=60_000, sector=True):
        pd = {kk: sign * v for kk, v in sk.poly_dict(poly).items()}
        T = ub.to_tensor(pd)
        root = ((F(0),)*3, (F(1),)*3)
        u0 = ub.bern_on_box(T, *root)
        if u0 <= target:
            return True, 1, u0
        pq = [(-u0, root[0], root[1])]
        cnt = 1; leaf = None
        while pq:
            neg, a, b = heapq.heappop(pq); u = -neg
            if not feas(a, b) or (sector and not sector_B(a, b, k)):
                continue
            if u <= target:
                leaf = u if leaf is None else max(leaf, u); continue
            w = [b[i]-a[i] for i in range(3)]
            ax = max(range(3), key=lambda i: w[i]); mid = (a[ax]+b[ax])/2
            for lo, hi in ((a[ax],mid),(mid,b[ax])):
                aa, bb = list(a), list(b); aa[ax],bb[ax]=lo,hi
                if feas(aa,bb) and (not sector or sector_B(tuple(aa),tuple(bb),k)):
                    u2 = ub.bern_on_box(T, tuple(aa), tuple(bb)); cnt += 1
                    if u2 <= target:
                        leaf = u2 if leaf is None else max(leaf, u2)
                    else:
                        heapq.heappush(pq, (-u2, tuple(aa), tuple(bb)))
            if cnt > max_boxes:
                return False, cnt, leaf if leaf is not None else u0
        return True, cnt, leaf if leaf is not None else u0
    return bnb


CASES = [
    ('1/100', F(6453, 10000)),
    ('1/50', F(1311, 2000)),
    ('1/30', F(1338, 2000)),
]

for name, hmax in CASES:
    bnb = make_bnb(hmax)
    print(f"\n=== ε0={name} hmax={hmax} ({float(hmax)}) ===", flush=True)
    for target_uv in (F(13,50), F(27,100)):
        worst = F(0); boxes = 0; closed = True
        for k in range(3):
            for i in range(3):
                cu, bu, wu = bnb(Dp[i], k, target_uv, 1)
                cl, bl, wl = bnb(Dp[i], k, target_uv, -1)
                worst = max(worst, wu, wl); boxes += bu+bl; closed &= cu and cl
        print(f"  uv target={target_uv}: closed={closed} worst={worst}={float(worst):.6f} boxes={boxes}", flush=True)
    # M 槽
    worstM = F(0); boxesM = 0; closedM = True
    for k in range(3):
        cu, bu, wu = bnb(Dp[k], k, F(53,100), 1)
        cl, bl, wl = bnb(Dp[k], k, F(53,100), -1)
        worstM = max(worstM, wu, wl); boxesM += bu+bl; closedM &= cu and cl
    print(f"  M target=53/100: closed={closedM} worst={worstM}={float(worstM):.6f} boxes={boxesM}", flush=True)
    # D_U
    cu, bu, wu = bnb(sk.D_SYM, 0, F(1,10), 1, sector=False)
    print(f"  D_U target=1/10: closed={cu} worst={wu}={float(wu):.6f} boxes={bu}", flush=True)
