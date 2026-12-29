# -*- coding: utf-8 -*-
"""[仅数值] 扫描 κ∈[1.635,1.64]：LP 值 / 对称化计划 sup / Ls，定位 F_q 与 ψ 的交叉。"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(HERE)
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'), os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import probe_gap as pg  # noqa

C = 0.2
CF = F(1, 5)


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def main():
    ks = [float(x) for x in sys.argv[1:]] or [1.6355, 1.636, 1.637, 1.638, 1.639, 1.64]
    rows = []
    for k in ks:
        t0 = time.time()
        v, s, z, pt, nw = pg.solve_lp(k, iters=12)
        zs = pg.symmetrize(z)
        ps = pg.extract_plan(zs)
        ss, pt_s = pg.plan_sup(ps, k)
        h = k - 1
        row = dict(kappa=k, lp_c=v / C, sup_sym_c=ss / C, psi=psi(h), gap_num=psi(h) - ss / C,
                   nW=nw, dt=time.time() - t0)
        rows.append(row)
        print(f"k={k:.5f} LP/c={v/C:.6f} sup_sym/c={ss/C:.6f} psi={psi(h):.6f} "
              f"psi-sup={psi(h)-ss/C:+.6f} nW={nw} {time.time()-t0:.1f}s", flush=True)
    json.dump(rows, open(os.path.join(HERE, "probe_kstar.json"), "w"), indent=1)


if __name__ == "__main__":
    main()