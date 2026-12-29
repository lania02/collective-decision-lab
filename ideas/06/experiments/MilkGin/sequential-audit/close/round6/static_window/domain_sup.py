# -*- coding: utf-8 -*-
"""域 sup 侧：纯静态策略在 D(1+h) 上的精确 Bernstein B&B 上界（Fraction）。

与先验 E_s(h) 不同，这里直接对世界 r 构造 regret 多项式。
策略：固定设计 d=(k,l)，确定性规则 rule。
  * k==l：观测 00/10/11；
  * k!=l：观测 00/01/10/11。
chamber am（最优动作）下 E(r)=Σ_o p_o(r)·(ACC[am]−ACC[rule[o]])。
sup_{D(1+h)} E = max_am B&B 上界。
"""
import os, sys, heapq
from fractions import Fraction as F

import common as C  # noqa: E402
import exact_static as es  # noqa: E402
sys.path.insert(0, os.path.join(C.ROOT, "seq"))
import seq_ub as ub  # noqa: E402

XVAR = [es.lin([0, 1, 0, 0]), es.lin([0, 0, 1, 0]), es.lin([0, 0, 0, 1])]
ONE = es.lin([1, 0, 0, 0])


def _one_m(i):
    return es.padd(ONE, es.pscale(XVAR[i], -1))


def _probs(d):
    k, l = d
    if k == l:
        q = XVAR[k]
        omq = _one_m(k)
        return [es.pmul(omq, omq),
                es.pscale(es.pmul(q, omq), 2),
                es.pmul(q, q)]
    q, s = XVAR[k], XVAR[l]
    omq, oms = _one_m(k), _one_m(l)
    return [es.pmul(omq, oms), es.pmul(omq, s),
            es.pmul(q, oms), es.pmul(q, s)]


def strategy_polys(d, rule):
    """返回 4 条 chamber 多项式（dict），am=0(MAJ),1,2,3。"""
    Ps = _probs(d)
    out = []
    for am in range(4):
        R = es.regret_poly(am)
        tot = {}
        for o, p in enumerate(Ps):
            act = R[rule[o]]
            tot = es.padd(tot, es.pmul(p, act))
        out.append(tot)
    return out


def feasible_box(a, b, h):
    """盒与 D(1+h) 相交：存在 i 使 min_box(r_j+r_l−r_i) ≤ h。"""
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if a[j] + a[l] - b[i] > h + F(1, 10**12):
            return False
    return True


def bound_box(Ts, a, b):
    return max(ub.bern_on_box(T, a, b) for T in Ts)


def sup_bnb(d, rule, h, max_boxes=200_000, depth_cap=14):
    """自适应剖分求 Bernstein 上界 U（acc 单位）。返回 (closed, boxes, U)。"""
    Ts = [ub.to_tensor(p) for p in strategy_polys(d, rule)]
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = bound_box(Ts, *root)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1
    closed = True
    worst = ub0
    while pq:
        neg, depth, _, a, b = heapq.heappop(pq)
        u = -neg
        if not feasible_box(a, b, h):
            continue
        if depth >= depth_cap:
            worst = max(worst, u)
            continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i])
        mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b)
            aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not feasible_box(aa, bb, h):
                continue
            u2 = bound_box(Ts, aa, bb)
            worst = max(worst, u2)
            cnt += 1
            heapq.heappush(pq, (-u2, depth + 1, cnt, aa, bb))
            if cnt > max_boxes:
                closed = False
                break
        if cnt > max_boxes:
            break
    return closed, cnt, worst


if __name__ == "__main__":
    # 见证 B：design (0,1) rule (3,2,1,0)，h=67/100
    h = F(67, 100)
    closed, boxes, U = sup_bnb((0, 1), (3, 2, 1, 0), h)
    psi = C.psi_val(h)
    print(f"h={h} U/c={float(U)/0.2:.6f} psi={float(psi):.6f} closed={closed} boxes={boxes}")
