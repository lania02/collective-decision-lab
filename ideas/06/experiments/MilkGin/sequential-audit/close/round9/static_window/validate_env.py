# -*- coding: utf-8 -*-
"""包络安全校验（非证明）：随机盒上 Taylor/termwise 上界必须 ≥ 网格最大值；多项式与 E_vec 一致。"""
import os, sys, random
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import cert_core as C

PLANS = [
    ("1.669", F(25, 78), F(1, 78)),
    ("1.67", F(12, 41), F(5, 123)),
    ("1.672", F(7, 24), F(1, 24)),
    ("1.674", F(36, 139), F(31, 417)),
    ("1.675", F(8, 31), F(7, 93)),
    ("1.68", F(11, 114), F(9, 38)),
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
    rng = random.Random(9)
    worst_gap = 1.0
    for k, wd, wp in PLANS:
        kappa = F(k); h = kappa - 1
        polys = R9.polys_f(wd, wp)
        for trial in range(40):
            # 随机盒（宽 0.02–0.2），中心在 [0.1,0.9]
            box = []
            for q in range(3):
                c = rng.uniform(0.1, 0.9); w = rng.uniform(0.02, 0.2)
                box.append((F(max(0, c - w/2)), F(min(1, c + w/2))))
            box = tuple(box)
            if C.outside_D(box, h):
                continue
            P = grid(box)
            dm = np.maximum.reduce([P[:, 0]+P[:, 1]+P[:, 2], 1-P[:, 0]+P[:, 1]+P[:, 2],
                                    1-P[:, 1]+P[:, 0]+P[:, 2], 1-P[:, 2]+P[:, 0]+P[:, 1]])
            P = P[dm <= 1 + float(h) + 1e-12]
            if len(P) == 0:
                continue
            for ch, poly in polys.items():
                v = fnum(poly, P)
                _, hi_t = C.iv_eval_termwise(poly, box)
                hi_y, _, _ = C.taylor_eval(poly, box, h)
                gap_t = float(hi_t) - v.max()
                gap_y = float(hi_y) - v.max()
                worst_gap = min(worst_gap, gap_t, gap_y)
                if gap_t < -1e-9 or gap_y < -1e-9:
                    print(f"FAIL {k} {ch} gap_t={gap_t} gap_y={gap_y}")
                    sys.exit(1)
    print(f"PASS 包络上界 ≥ 网格最大值；最薄余量={worst_gap:.2e}（多项式沿 R8 已对账的 gen_plan）")


if __name__ == "__main__":
    main()
