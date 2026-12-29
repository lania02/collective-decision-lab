# -*- coding: utf-8 -*-
"""诊断：1.64 计划 B&B 包络；按不同内部目标 δ 强制细分，测闭合与盒数。"""
import os, sys, heapq, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'), os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import exact_static as es  # noqa
import cert_gap as cg  # noqa
import probe_gap as pg  # noqa

C = F(1, 5)


def rationalize(plan, D=1000):
    def rd(x): return F(x).limit_denominator(D)
    root = [rd(x) for x in plan['root']]; s = sum(root); root = [x / s for x in root]
    node, leaf = {}, {}
    for k, v in plan['node'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        node[k] = [x / s if s > 0 else F(0) for x in vv]
    for k, v in plan['leaf'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        leaf[k] = [x / s if s > 0 else F(0) for x in vv]
    return dict(root=root, node=node, leaf=leaf)


def bnb(Ts, h, target, max_boxes=300_000):
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    ub0 = max(cg.ub.bern_on_box(T, *root) for T in Ts)
    pq = [(-ub0, 0, 0, root[0], root[1])]
    cnt = 1; leaf = None; closed = True
    while pq:
        neg, _, _, a, b = heapq.heappop(pq)
        u = -neg
        if not cg.feasible_box(a, b, h):
            continue
        if u <= target:
            leaf = u if leaf is None else max(leaf, u); continue
        w = [b[i] - a[i] for i in range(3)]
        ax = max(range(3), key=lambda i: w[i]); mid = (a[ax] + b[ax]) / 2
        for lo, hi in ((a[ax], mid), (mid, b[ax])):
            aa = list(a); bb = list(b); aa[ax] = lo; bb[ax] = hi
            aa, bb = tuple(aa), tuple(bb)
            if not cg.feasible_box(aa, bb, h): continue
            u2 = max(cg.ub.bern_on_box(T, aa, bb) for T in Ts)
            cnt += 1
            if u2 <= target:
                leaf = u2 if leaf is None else max(leaf, u2)
            else:
                heapq.heappush(pq, (-u2, 0, cnt, aa, bb))
            if cnt > max_boxes: closed = False; break
        if cnt > max_boxes: break
    return closed, cnt, (leaf if leaf is not None else ub0)


def main():
    k = 1.64
    v, s, z, pt, nw = pg.solve_lp(k, iters=12)
    zs = pg.symmetrize(z); ps = pg.extract_plan(zs)
    plan = rationalize(ps, 1000)
    h = F(k) - 1
    polys = [cg.plan_poly(plan, am) for am in range(4)]
    Ts = [cg.ub.to_tensor(p) for p in polys]
    root = ((F(0), F(0), F(0)), (F(1), F(1), F(1)))
    for am in range(4):
        print(f"chamber {am} root bound/c={cg.ub.bern_on_box(Ts[am], *root)/C:.6f}")
    # Ls orbit
    worlds = [[h, F(1, 3), F(1, 3)], [F(1, 3), h, F(1, 3)], [F(1, 3), F(1, 3), h]]
    import certify_static as cs
    Ls, _ = cs.lower_bound_exact(worlds, [F(1, 3)] * 3)
    print(f"Ls/c={Ls/C:.6f}")
    for dg in (0, 2e-5, 5e-5, 1e-4):
        target = Ls - C * dg
        t0 = time.time()
        closed, boxes, Uq = bnb(Ts, h, target)
        print(f"dg={dg:.0e} target/c={target/C:.6f} closed={closed} boxes={boxes} "
              f"Uq/c={Uq/C:.6f} margin/c={(Ls-Uq)/C:.6f} {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
