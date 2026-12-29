# -*- coding: utf-8 -*-
"""R10 探查 1：h=0.70 Krawczyk 盒半径/dh 扫描 + 失败分量定位（float 中心，严格区间算术）。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63]}

RADII = [
    (0.001, 0.0005, 0.0006, 0.005),
    (0.0005, 0.00025, 0.0003, 0.0025),
    (0.0002, 0.0001, 0.00012, 0.001),
    (0.003, 0.0015, 0.002, 0.015),
]
DHS = [0.0, 0.001, 0.0025, 0.005]

for hf in [0.70]:
    xf, _, _ = kkt_mu.numeric_root("I", hf, GUESSES["I"])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J("I", h0, x0)
    Y, det = rigid.exact_inv(J0)
    print(f"h={hf} root={np.round(xf,5)} det={det}")
    for dh in DHS:
        h_iv = IV(hf - dh, hf + dh) if dh > 0 else IV(h0, h0)
        for r in RADII:
            res = rigid.krawczyk("I", h0, x0, r, h_iv=h_iv, Y=Y, J0=J0)
            print(f"  dh={dh} r={r} incl={res['inclusion']} in_box={res['in_box']} "
                  f"contract={np.round(res['contraction'],3)}")
