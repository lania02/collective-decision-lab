# -*- coding: utf-8 -*-
"""R8：可行域 U(ε0) 上约束感知 Bernstein B&B，严格 D_U^*/L^*。

U(ε0) = {r∈[0,1]^3: r_j+r_l−r_i ≤ hmax ∀i}，hmax=h_q+ε0（并集上界，保守）。
盒剪枝复用 cert_gap.feasible_box 口径；Bernstein 包络复用 seq_ub（Fraction 精确）。
"""
import os, sys, heapq, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R7)
sys.path.insert(0, os.path.join(ROOT, 'seq'))
import skeleton as sk  # noqa: E402
import seq_ub as ub  # noqa: E402


def feas_box(a, b, h):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > h + F(1, 10**12):
            return False
    return True


def _tensor(pdict):
    return ub.to_tensor(pdict)


def bnb_target(T, hmaxF, target, max_boxes=200_000):
    """盒剪枝 Bernstein B&B，证明 max T ≤ target。

    返回 (closed, boxes, worst_leaf_upper)。closed=True 且队列为空 ⟹ 严格上界 target。
    """
    root = ((F(0),) * 3, (F(1),) * 3)
    if not feas_box(*root, hmaxF):
        return True, 0, target
    u0 = ub.bern_on_box(T, *root)
    if u0 <= target:
        return True, 1, u0
    pq = [(-u0, root[0], root[1])]
    cnt = 1
    closed = True
    leaf = None
    while pq:
        neg, a, b = heapq.heappop(pq)
        u = -neg
        if not feas_box(a, b, hmaxF):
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
            if feas_box(aa, bb, hmaxF):
                u2 = ub.bern_on_box(T, aa, bb)
                cnt += 1
                if u2 <= target:
                    leaf = u2 if leaf is None else max(leaf, u2)
                else:
                    heapq.heappush(pq, (-u2, aa, bb))
        if cnt > max_boxes:
            closed = False
            break
    worst = leaf if leaf is not None else u0
    return closed, cnt, worst


def feasible_bounds(eps0, target_DU=F(1, 10), target_L=F(53, 100),
                   max_boxes=200_000):
    # 有理上界：6453/10000=0.6453 ≥ h_q+1/100≈0.6452896（保守放大可行域，证书有效）
    hmaxF = F(6453, 10000)
    hmax = float(hmaxF)
    Dpd = sk.poly_dict(sk.D_SYM)
    TD = _tensor(Dpd)
    Tn = _tensor({k: -v for k, v in Dpd.items()})

    t0 = time.time()
    cU, bU, wU = bnb_target(TD, hmaxF, target_DU, max_boxes)
    # D_L 仅数值参考（证明不需要下界）；不强制闭合
    cL, bL, wL = bnb_target(Tn, hmaxF, F(1, 2), max_boxes)
    D_U = wU
    dt_D = time.time() - t0

    L = F(0)
    part = []
    t1 = time.time()
    for i in range(3):
        Di = sk.sp.diff(sk.D_SYM, sk.R[i])
        pd = sk.poly_dict(Di)
        Ti = _tensor(pd)
        Tin = _tensor({k: -v for k, v in pd.items()})
        cu, bu, ui = bnb_target(Ti, hmaxF, target_L, max_boxes)
        cl, bl, li = bnb_target(Tin, hmaxF, target_L, max_boxes)
        # li = sup(−D_i) 上界；|D_i| ≤ max(ui, li)
        Li = max(ui, li)
        L = max(L, Li)
        part.append(dict(i=i, upper=str(ui), lower=str(-li), abs_bound=str(Li),
                         boxes=bu + bl, closed=bool(cu and cl)))
    dt_L = time.time() - t1
    return dict(
        hmax=str(hmaxF), hmax_f=hmax,
        D_upper_target=str(target_DU), D_upper=str(D_U), D_upper_f=float(D_U),
        D_upper_frac=D_U,
        D_closed=bool(cU), D_boxes=bU, D_dt=dt_D,
        D_lower_note='D 下界不进证明；立方粗界 −1/3（R7）',
        L_target=str(target_L), L=str(L), Lf=float(L), L_frac=L,
        L_closed=all(p['closed'] for p in part), L_boxes=sum(p['boxes'] for p in part),
        L_dt=dt_L, partials=part,
    )


if __name__ == '__main__':
    r = feasible_bounds(1 / 100)
    for k, v in r.items():
        print(k, '=', v)
