# -*- coding: utf-8 -*-
"""R9：方向感知（M/uv 分槽）可行域 Bernstein B&B，严格 D_U / L_M / L_uv。

口径沿用 MODEL.md / R7 / R8，未改定义。
- 可行域 U(hmax)={r∈[0,1]^3: r_j+r_l−r_i≤hmax ∀i}，hmax 为 h=κ−1 的保守有理上界。
- 扇区 S_k：r_k≥r_j,r_l；chamber B：r_k≥1/2（证明中 uv/Lipschitz 界只用于 chamber B）。
- M 槽：扇区内 ∂_k D（用于 g'(h)−wL_M>0 系数核验）。
- uv 槽：扇区内 ∂_i D（i≠k），用于 (1/9)(u'^2+v'^2)−wL_uv(|u'|+|v'|) 联合配平方。

Fraction 精确；无浮点进入证明链。
"""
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

HALF = F(1, 2)
Dp = [sp.diff(sk.D_SYM, sk.R[i]) for i in range(3)]


def _feas(a, b, hmax):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > hmax:
            return False
    return True


def _sector_B(a, b, k):
    o = [j for j in range(3) if j != k]
    if b[k] < HALF:
        return False
    return b[k] >= a[o[0]] and b[k] >= a[o[1]]


def bnb(poly, k, hmax, target, sign=1, sector=True, max_boxes=200_000):
    """Bernstein 目标 B&B：证明 max T ≤ target。

    返回 (closed, boxes, worst_leaf_upper)。closed=True 且队列为空 ⟹ 严格上界 target。
    """
    pd = {kk: sign * v for kk, v in sk.poly_dict(poly).items()}
    T = ub.to_tensor(pd)
    root = ((F(0),) * 3, (F(1),) * 3)
    u0 = ub.bern_on_box(T, *root)
    if u0 <= target:
        return True, 1, u0
    pq = [(-u0, root[0], root[1])]
    cnt = 1
    leaf = None
    while pq:
        neg, a, b = heapq.heappop(pq)
        u = -neg
        if not _feas(a, b, hmax) or (sector and not _sector_B(a, b, k)):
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
            if _feas(aa, bb, hmax) and (not sector or _sector_B(aa, bb, k)):
                u2 = ub.bern_on_box(T, aa, bb)
                cnt += 1
                if u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, aa, bb))
        if cnt > max_boxes:
            return False, cnt, leaf if leaf is not None else u0
    return True, cnt, leaf if leaf is not None else u0


def feasible_bounds(hmaxF, target_DU=F(1, 10), target_LM=F(53, 100),
                   target_Luv=F(13, 50), max_boxes=200_000):
    """返回 D_U、L_M、L_uv 的 Fraction 叶子最劣上界与盒数/闭合状态。"""
    t0 = time.time()
    # D_U：整个可行域（不扇区）
    cU, bU, wU = bnb(sk.D_SYM, 0, hmaxF, target_DU, sector=False, max_boxes=max_boxes)
    dt_D = time.time() - t0

    t1 = time.time()
    # M 槽：扇区 S_k 的 ∂_k D（正/负两向）
    LM = F(0); boxesM = 0; closedM = True; partM = []
    for k in range(3):
        cu, bu, wu = bnb(Dp[k], k, hmaxF, target_LM, 1, sector=True, max_boxes=max_boxes)
        cl, bl, wl = bnb(Dp[k], k, hmaxF, target_LM, -1, sector=True, max_boxes=max_boxes)
        wi = max(wu, wl)
        LM = max(LM, wi); boxesM += bu + bl; closedM &= cu and cl
        partM.append(dict(i=k, upper=str(wu), lower=str(-wl), boxes=bu + bl,
                          closed=bool(cu and cl)))
    # uv 槽：扇区 S_k 的 ∂_i D（i≠k）
    Luv = F(0); boxesuv = 0; closeduv = True; partuv = []
    for k in range(3):
        for i in range(3):
            if i == k:
                continue
            cu, bu, wu = bnb(Dp[i], k, hmaxF, target_Luv, 1, sector=True, max_boxes=max_boxes)
            cl, bl, wl = bnb(Dp[i], k, hmaxF, target_Luv, -1, sector=True, max_boxes=max_boxes)
            wi = max(wu, wl)
            Luv = max(Luv, wi); boxesuv += bu + bl; closeduv &= cu and cl
            partuv.append(dict(sector=k, i=i, upper=str(wu), lower=str(-wl),
                               boxes=bu + bl, closed=bool(cu and cl)))
    dt_L = time.time() - t1
    return dict(
        hmax=str(hmaxF), hmax_f=float(hmaxF),
        D_upper_target=str(target_DU), D_upper=str(wU), D_upper_f=float(wU),
        D_closed=bool(cU), D_boxes=bU, D_dt=dt_D,
        L_M_target=str(target_LM), L_M=str(LM), L_M_f=float(LM),
        L_M_closed=bool(closedM), L_M_boxes=boxesM, L_M_dt=dt_L, part_M=partM,
        L_uv_target=str(target_Luv), L_uv=str(Luv), L_uv_f=float(Luv),
        L_uv_closed=bool(closeduv), L_uv_boxes=boxesuv, part_uv=partuv,
    )
