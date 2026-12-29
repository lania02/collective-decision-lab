# -*- coding: utf-8 -*-
"""R9 scratch: float B&B 快速探路 sector 偏导极值（非证书）。"""
import os, sys, heapq, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

HQ = float(sk.HQ)
Dp = [sp.lambdify(sk.R, sp.diff(sk.D_SYM, ri), 'numpy' if False else 'math') for ri in sk.R]
Df = sp.lambdify(sk.R, sk.D_SYM, 'math')


def feas(a, b, hmax):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > hmax + 1e-12:
            return False
    return True


def sector(a, b, k):
    o = [j for j in range(3) if j != k]
    return b[k] >= a[o[0]] - 1e-12 and b[k] >= a[o[1]] - 1e-12


def box_upper(Tpoly, a, b):
    """float 盒上界：Bernstein 不够快，用盒端点 + 线性插值粗界（探针用）。"""
    pts = [(a[0],a[1],a[2]),(b[0],a[1],a[2]),(a[0],b[1],a[2]),(a[0],a[1],b[2]),
           (b[0],b[1],a[2]),(b[0],b[1],b[2]),(b[0],a[1],b[2]),(a[0],b[1],b[2])]
    return max(Tpoly(*p) for p in pts)


def bnb(idx, k, hmax, target, sign, max_boxes=60_000):
    T = Dp[idx] if sign > 0 else lambda *x: -Dp[idx](*x)
    root = ((0.,)*3, (1.,)*3)
    u0 = box_upper(T, *root)
    if u0 <= target:
        return True, 1, u0
    pq = [(-u0, root[0], root[1])]
    cnt = 1; leaf = None; closed = True
    while pq:
        neg, a, b = heapq.heappop(pq); u = -neg
        if not feas(a, b, hmax) or not sector(a, b, k):
            continue
        if u <= target:
            leaf = u if leaf is None else max(leaf, u); continue
        w = [b[i]-a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i]); mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax],mid),(mid,b[ax])):
            aa, bb = list(a), list(b); aa[ax],bb[ax]=lo,hi
            if feas(aa,bb,hmax) and sector(aa,bb,k):
                u2 = box_upper(T, aa, bb); cnt += 1
                if u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, tuple(aa), tuple(bb)))
        if cnt > max_boxes:
            closed = False; break
    return closed, cnt, leaf if leaf is not None else u0


for eps in (1/100, 1/50, 1/30):
    hmax = HQ + eps
    print(f"\n=== eps={eps:.4f} hmax={hmax:.5f} ===", flush=True)
    for target in (0.26, 0.27, 0.28):
        t0=time.time(); wM=wuv=0.; nM=nuv=0
        for k in range(3):
            for i in range(3):
                cu,bu,wu = bnb(i,k,hmax,target,1)
                cl,bl,wl = bnb(i,k,hmax,target,-1)
                w = max(wu,wl)
                if i==k: wM=max(wM,w); nM+=bu+bl
                else: wuv=max(wuv,w); nuv=bu+bl
        print(f" target={target}: worstM={wM:.4f} worstuv={wuv:.4f} boxes M={nM} uv={nuv} dt={time.time()-t0:.1f}s", flush=True)
