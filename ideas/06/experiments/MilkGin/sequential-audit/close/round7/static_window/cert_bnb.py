# -*- coding: utf-8 -*-
"""R7 分 chamber 自适应 Bernstein B&B：静态混合计划 sup 严格上界。

与 R6 全局包络不同：只在对应 argmax 区域内剖分该 chamber 多项式；
区域 = 有序序 r1≥r2≥r3 ∩ D(κ)，MAJ 区 r1≤1/2，J1 区 r1≥1/2（am=2,3 由对称略去）。
"""
import os, sys, heapq
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "seq"))
import polys, seq_ub as ub  # noqa: E402

HALF = F(1, 2)


def feasible_D(a, b, h):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > h + F(1, 10**12):
            return False
    return True


def region_hit(a, b, chamber):
    """盒与有序 chamber 区域是否相交（保守）。"""
    eps = F(1, 10**12)
    # 有序 r1>=r2>=r3：存在 r1>=r2 需 b[0]>=a[1]；存在 r2>=r3 需 b[1]>=a[2]
    if b[0] < a[1] - eps:
        return False
    if b[1] < a[2] - eps:
        return False
    if chamber == "MAJ":
        return a[0] <= HALF + eps
    else:  # J1
        return b[0] >= HALF - eps


def box_ok(a, b, chamber, h):
    return feasible_D(a, b, h) and region_hit(a, b, chamber)


def bnb_chamber(T, chamber, h, target, max_boxes=200_000, depth_cap=40):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    if not box_ok(*root, chamber, h):
        return True, 0, F(0), F(0)
    ub0 = ub.bern_on_box(T, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1; leaf = F(0); closed = True
    while pq:
        neg, depth, _, a, b = heapq.heappop(pq)
        u = -neg
        if not box_ok(a, b, chamber, h):
            continue
        w = [b[i]-a[i] for i in range(3)]
        # 跨 r1=1/2 边界的盒先沿 r1 在 1/2 处切开，避免把另一 chamber 的包络并入
        if a[0] < HALF < b[0]:
            ax, mid = 0, HALF
        else:
            ax = max(range(3), key=lambda i: w[i])
            mid = (a[ax]+b[ax])/2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax]=lo; bb[ax]=hi
            aa, bb = tuple(aa), tuple(bb)
            if not box_ok(aa, bb, chamber, h):
                continue
            u2 = ub.bern_on_box(T, aa, bb)
            cnt += 1
            if u2 > target:
                heapq.heappush(pq, (-u2, depth+1, cnt, aa, bb))
            else:
                leaf = max(leaf, u2)  # 已被证 ≤ target 的叶子盒界
            if cnt > max_boxes or depth+1 > depth_cap:
                closed = False; break
        if cnt > max_boxes or depth+1 > depth_cap:
            closed = False; break
    open_max = -pq[0][0] if pq else F(0)
    return closed, cnt, leaf, open_max


def certify(x, kappa, max_boxes=200_000):
    h = F(kappa) - 1
    psi = 2*h - 1 + h*h*(1-2*h)/3 + F(2, 81)
    target = F(1, 5) * psi
    Pol = {am: polys.plan_poly(am, x) for am in (0, 1)}
    Ts = {am: ub.to_tensor(Pol[am]) for am in Pol}
    res = {}
    worst = F(0); total = 0; open_max = F(0)
    for am, ch in ((0, "MAJ"), (1, "J1")):
        closed, boxes, U, op = bnb_chamber(Ts[am], ch, h, target, max_boxes)
        res[ch] = dict(closed=closed, boxes=boxes, U_acc=str(U),
                       U_c=str(U/F(1, 5)), U_c_float=float(U/F(1, 5)),
                       open_max_c=str(op/F(1, 5)), open_max_c_float=float(op/F(1, 5)))
        worst = max(worst, U); open_max = max(open_max, op); total += boxes
    U_c = worst/F(1, 5)
    margin = psi - U_c
    passed = bool(all(v["closed"] for v in res.values()) and U_c < psi)
    return dict(kappa=str(kappa), h=str(h), psi_c=str(psi), psi_c_float=float(psi),
                U_c=str(U_c), U_c_float=float(U_c), margin_c=str(margin),
                margin_c_float=float(margin), open_max_c=str(open_max/F(1,5)),
                open_max_c_float=float(open_max/F(1,5)), boxes=total, chambers=res, PASS=passed)
