# -*- coding: utf-8 -*-
"""[探索/非证书] 在 h>h_q 各点跑切平面 LP，提取对称有理计划，打印节点/叶节点参数与 sup。"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import probe_gap as pg  # noqa: E402

C = 0.2


def main():
    out = []
    for k in [1.636, 1.6375, 1.64]:
        t0 = time.time()
        v, s, z, pt, nw = pg.solve_lp(k, iters=12)
        zs = pg.symmetrize(z)
        ps = pg.extract_plan(zs)
        ss, pt_s = pg.plan_sup(ps, k)
        pf, pr = pg.round_plan(ps, den=1000)
        sf, pt_f = pg.plan_sup(pf, k)
        rec = dict(kappa=k, lp_c=v / C, sup_sym_c=ss / C, sup_round_c=sf / C,
                   pt_sym=list(map(float, pt_s)), pt_round=list(map(float, pt_f)),
                   plan_frac=pr, dt=time.time() - t0)
        out.append(rec)
        print(f"k={k} LP/c={v/C:.6f} sym={ss/C:.6f} round={sf/C:.6f} "
              f"({rec['dt']:.1f}s)")
        print("  root:", pr['root'])
        for kk, vv in pr['node'].items():
            print(f"  node {kk}: {vv}")
        for kk, vv in pr['leaf'].items():
            if any(x != '0' for x in vv):
                print(f"  leaf {kk}: {vv}")
    json.dump(out, open(os.path.join(HERE, 'lp_plan_probe.json'), 'w'),
              indent=1, default=str)


if __name__ == "__main__":
    main()
