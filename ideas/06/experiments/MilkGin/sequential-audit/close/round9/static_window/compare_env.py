# -*- coding: utf-8 -*-
"""对比 termwise / Taylor 包络在样本盒上的松紧（数值诊断，非证书）。"""
import os, sys
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import cert_core as C


def grid(box, n=13):
    g = [np.linspace(float(l), float(u), n) for l, u in box]
    G = np.meshgrid(*g, indexing="ij")
    return np.stack([x.ravel() for x in G], -1)


def fnum(poly, P):
    out = np.zeros(len(P))
    for (a, b, c), v in poly.items():
        out += float(v) * P[:, 0]**a * P[:, 1]**b * P[:, 2]**c
    return out


def main():
    wd, wp = F(7, 24), F(1, 24)
    polys = R9.polys_f(wd, wp)
    boxes = [
        ((F(0), F(1)), (F(0), F(1)), (F(0), F(1))),
        ((F(22021, 32768), F(11011, 16384)),
         (F(5263, 16384), F(329, 1024)),
         (F(5263, 16384), F(329, 1024))),
        ((F(31, 100), F(33, 100)), (F(31, 100), F(33, 100)),
         (F(66, 100), F(68, 100))),
    ]
    for bi, box in enumerate(boxes):
        P = grid(box)
        print(f"盒 {bi}: r1={box[0]} r2={box[1]} r3={box[2]}")
        for ch, poly in polys.items():
            lo_t, hi_t = C.iv_eval_termwise(poly, box)
            hi_y, lo_y, det = C.taylor_eval(poly, box)
            v = fnum(poly, P)
            print(f"  [{ch}] termwise_hi={float(hi_t):.7f} taylor_hi={float(hi_y):.7f} "
                  f"grid_max={v.max():.7f} taylor_overshoot={float(hi_y-v.max()):.2e} "
                  f"termwise_overshoot={float(hi_t-v.max()):.2e}")


if __name__ == "__main__":
    main()
