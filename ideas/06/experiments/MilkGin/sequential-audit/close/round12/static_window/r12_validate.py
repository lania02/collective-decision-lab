# -*- coding: utf-8 -*-
"""R12 包络安全校验（非证明）：随机盒上 Taylor3 上界必须 ≥ 网格最大值；
与 R9 Taylor 上界对账。最薄余量记录在 r12_validate.json。"""
import os, sys, random, json
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round10", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r12_common as C12
import r12_core as C12C
import cert_core as C9

PLANS = [
    ("1.669", F(149, 465), F(2, 155)),
    ("1.668", F(19, 60), F(1, 60)),
    ("1.6685", F(25, 78), F(1, 78)),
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
    rng = random.Random(12)
    worst12 = worst9 = 1.0
    fails = []
    for k, wd, wp in PLANS:
        kappa = F(k); h = kappa - 1
        polys = C12.polys_f(wd, wp)
        for trial in range(40):
            box = []
            for q in range(3):
                cc = rng.uniform(0.1, 0.9); w = rng.uniform(0.02, 0.2)
                box.append((F(max(0, cc - w/2)), F(min(1, cc + w/2))))
            box = tuple(box)
            if C9.outside_D(box, h):
                continue
            P = grid(box)
            dm = np.maximum.reduce([P[:, 0]+P[:, 1]+P[:, 2], 1-P[:, 0]+P[:, 1]+P[:, 2],
                                    1-P[:, 1]+P[:, 0]+P[:, 2], 1-P[:, 2]+P[:, 0]+P[:, 1]])
            P = P[dm <= 1 + float(h) + 1e-12]
            if len(P) == 0:
                continue
            for ch, poly in polys.items():
                v = fnum(poly, P)
                hi12, _, _ = C12C.taylor_env(poly, box, h)
                hi9, _, _ = C9.taylor_eval(poly, box, h)
                gap12 = float(hi12) - v.max()
                gap9 = float(hi9) - v.max()
                worst12 = min(worst12, gap12); worst9 = min(worst9, gap9)
                if gap12 < -1e-9:
                    fails.append((k, ch, gap12, gap9))
                    print(f"FAIL {k} {ch} gap12={gap12:.2e} gap9={gap9:.2e}")
    rep = dict(worst_gap_r12=worst12, worst_gap_r9=worst9, fails=fails)
    json.dump(rep, open(os.path.join(HERE, "r12_validate.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(f"PASS 三阶 Taylor 上界 ≥ 网格最大值；最薄余量 R12={worst12:.2e} R9={worst9:.2e}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
