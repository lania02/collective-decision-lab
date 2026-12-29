# -*- coding: utf-8 -*-
"""[仅数值] R6 探索：LP 计划概率 + 多分母有理化 sup 对比。"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'), os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import probe_gap as pg  # noqa

C = 0.2


def rationalize(plan, D):
    def rd(x):
        return F(x).limit_denominator(D)
    root = [rd(x) for x in plan['root']]
    s = sum(root); root = [x / s for x in root]
    node, leaf = {}, {}
    for k, v in plan['node'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        node[k] = [x / s if s > 0 else F(0) for x in vv]
    for k, v in plan['leaf'].items():
        vv = [rd(x) for x in v]; s = sum(vv)
        leaf[k] = [x / s if s > 0 else F(0) for x in vv]
    return dict(root=root, node=node, leaf=leaf)


def to_float(p):
    return dict(root=[float(x) for x in p['root']],
                node={k: [float(x) for x in v] for k, v in p['node'].items()},
                leaf={k: [float(x) for x in v] for k, v in p['leaf'].items()})


def main():
    k = float(sys.argv[1]) if len(sys.argv) > 1 else 1.64
    v, s, z, pt, nw = pg.solve_lp(k, iters=12)
    zs = pg.symmetrize(z)
    ps = pg.extract_plan(zs)
    print("== root", ps['root'])
    for kk, vv in ps['node'].items():
        print("node", kk, [round(x, 5) for x in vv])
    for kk, vv in ps['leaf'].items():
        if any(x > 1e-9 and x < 1 - 1e-9 for x in vv):
            print("leaf", kk, [round(x, 5) for x in vv])
    ss, pt_s = pg.plan_sup(ps, k)
    print(f"raw sup_sym/c={ss/C:.6f}")
    for D in (120, 200, 300, 500, 1000, 2000, 5000):
        pf = rationalize(ps, D)
        sf, _ = pg.plan_sup(to_float(pf), k)
        print(f"D={D:5d} sup_round/c={sf/C:.6f}")


if __name__ == "__main__":
    main()
