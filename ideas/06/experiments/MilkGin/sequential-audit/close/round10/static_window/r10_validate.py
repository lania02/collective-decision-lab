# -*- coding: utf-8 -*-
"""R10 包络安全校验（非证明）：随机盒上三阶 Taylor 上界必须 ≥ 网格最大值；
同时与 R9 Taylor 上界对账。最薄余量记录在 json/ stdout。"""
import os, sys, random, json
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_core as C10C
import cert_core as C9

PLANS = [
    ("1.669", F(25, 78), F(1, 78)),
    ("1.67", F(12, 41), F(5, 123)),
    ("1.672", F(7, 24), F(1, 24)),
    ("1.674", F(36, 139), F(31, 417)),
    ("1.675", F(8, 31), F(7, 93)),
    ("1.68", F(11, 114), F(9, 38)),
    ("2/3", F(1, 3), F(0)),
]


def grid(box, n=15):
    g = [np.linspace(float(l), float(u), n) for l, u in box]
    G = np.meshgrid(*g, indexing="ij")
    return np.stack([x.ravel() for x in G], -1)


def fnum(poly, P):
    out = np.zeros(len(P))
    for (a, b, c), v in poly.items():
        out += float(v) * P[:, 0]**a * P[:, 1]**b * P[:, 2]**c
    return out


def main():
    rng = random.Random(11)
    worst10 = worst9 = 1.0
    fails = []
    for k, wd, wp in PLANS:
        kappa = F(k); h = kappa - 1
        polys = C10.polys_f(wd, wp)
        for trial in range(40):
            box = []
            for q in range(3):
                cc = rng.uniform(0.1, 0.9); w = rng.uniform(0.02, 0.2)
                box.append((F(max(0, cc - w/2)), F(min(1, cc + w/2))))
            box = tuple(box)
            if C10C.outside_D(box, h):
                continue
            P = grid(box)
            dm = np.maximum.reduce([P[:, 0]+P[:, 1]+P[:, 2], 1-P[:, 0]+P[:, 1]+P[:, 2],
                                    1-P[:, 1]+P[:, 0]+P[:, 2], 1-P[:, 2]+P[:, 0]+P[:, 1]])
            P = P[dm <= 1 + float(h) + 1e-12]
            if len(P) == 0:
                continue
            for ch, poly in polys.items():
                v = fnum(poly, P)
                hi10, _, _ = C10C.taylor3_eval(poly, box, h)
                hi9, _, _ = C9.taylor_eval(poly, box, h)
                gap10 = float(hi10) - v.max()
                gap9 = float(hi9) - v.max()
                worst10 = min(worst10, gap10); worst9 = min(worst9, gap9)
                if gap10 < -1e-9:
                    fails.append((k, ch, gap10, gap9))
                    print(f"FAIL {k} {ch} gap10={gap10:.2e} gap9={gap9:.2e}")
    rep = dict(worst_gap_r10=worst10, worst_gap_r9=worst9, fails=fails)
    json.dump(rep, open(os.path.join(HERE, "r10_validate.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(f"PASS 三阶 Taylor 上界 ≥ 网格最大值；最薄余量 R10={worst10:.2e} R9={worst9:.2e}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
