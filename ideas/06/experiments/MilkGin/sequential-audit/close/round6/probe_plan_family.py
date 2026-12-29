# -*- coding: utf-8 -*-
"""[仅数值] 近 h_q 的 LP 最优对称计划参数随 Δ=κ−(1+h_q) 的变化，供 T1 猜显式族。"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(HERE)
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'), os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
import probe_gap as pg  # noqa

H_Q = (5 + 105 ** 0.5) / 24


def main():
    deltas = [float(x) for x in sys.argv[1:]] or [2e-4, 5e-4, 1e-3, 2e-3, 4e-3]
    rows = []
    for d in deltas:
        k = 1 + H_Q + d
        t0 = time.time()
        v, s, z, pt, nw = pg.solve_lp(k, iters=14)
        zs = pg.symmetrize(z)
        ps = pg.extract_plan(zs)
        row = {
            "kappa": k, "delta": d,
            "lp_c": v / 0.2, "sup_c": s / 0.2,
            "node00": [round(x, 5) for x in ps['node']['0,0']],
            "node10": [round(x, 5) for x in ps['node']['0,1']],
            "leaf0011": [round(x, 5) for x in ps['leaf']['0,0,1,1']],
            "leaf0010": [round(x, 5) for x in ps['leaf']['0,0,1,0']],
            "leaf0001": [round(x, 5) for x in ps['leaf']['0,0,0,1']],
            "leaf0111": [round(x, 5) for x in ps['leaf']['0,1,1,1']],
            "leaf0110": [round(x, 5) for x in ps['leaf']['0,1,1,0']],
            "leaf0101": [round(x, 5) for x in ps['leaf']['0,1,0,1']],
            "pt": [round(x, 5) for x in pt],
            "t": round(time.time() - t0, 1),
        }
        rows.append(row)
        print(f"Δ={d:.4g} LP/c={row['lp_c']:.6f} sup/c={row['sup_c']:.6f} "
              f"a={row['node00']} q(0011)={row['leaf0011']} pt={row['pt']} ({row['t']}s)", flush=True)
    json.dump(rows, open(os.path.join(HERE, "probe_plan_family.json"), "w"), indent=1)


if __name__ == "__main__":
    main()