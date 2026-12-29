# -*- coding: utf-8 -*-
"""R11 包络安全校验（非证明）：随机盒上 Taylor3 上界必须 ≥ 网格最大值；
与 R9 Taylor 上界对账。最薄余量记录在 json/stdout。"""
import os, sys, random, json
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round10", "static_window"))
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r11_common as C11
import r11_core as C11C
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
    rng = random.Random(11)
    worst11 = worst9 = 1.0
    fails = []
    for k, wd, wp in PLANS:
        kappa = F(k); h = kappa - 1
        polys = C11.polys_f(wd, wp)
        for trial in range(40):
            box = []
            for q in range(3):
                cc = rng.uniform(0.1, 0.9); w = rng.uniform(0.02, 0.2)
                box.append((F(max(0, cc - w/2)), F(min(1, cc + w/2))))
            box = tuple(box)
            if C11C.outside_D(box, h):
                continue
            P = grid(box)
            dm = np.maximum.reduce([P[:, 0]+P[:, 1]+P[:, 2], 1-P[:, 0]+P[:, 1]+P[:, 2],
                                    1-P[:, 1]+P[:, 0]+P[:, 2], 1-P[:, 2]+P[:, 0]+P[:, 1]])
            P = P[dm <= 1 + float(h) + 1e-12]
            if len(P) == 0:
                continue
            for ch, poly in polys.items():
                v = fnum(poly, P)
                hi11, _, _ = C11C.taylor_env(poly, box, h)
                hi9, _, _ = C9.taylor_eval(poly, box, h)
                gap11 = float(hi11) - v.max()
                gap9 = float(hi9) - v.max()
                worst11 = min(worst11, gap11); worst9 = min(worst9, gap9)
                if gap11 < -1e-9:
                    fails.append((k, ch, gap11, gap9))
                    print(f"FAIL {k} {ch} gap11={gap11:.2e} gap9={gap9:.2e}")
    rep = dict(worst_gap_r11=worst11, worst_gap_r9=worst9, fails=fails)
    json.dump(rep, open(os.path.join(HERE, "r11_validate.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print(f"PASS 三阶 Taylor 上界 ≥ 网格最大值；最薄余量 R11={worst11:.2e} R9={worst9:.2e}")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
