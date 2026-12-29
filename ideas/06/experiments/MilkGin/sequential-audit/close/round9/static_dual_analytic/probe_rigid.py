# -*- coding: utf-8 -*-
"""R9 探查 3：严格有理逆 Krawczyk 在各样本上的包含/收缩/可达 h 半宽。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import kkt_mu  # noqa: E402
import rigid  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
RADII = [
    (F := 0.003, 0.0015, 0.002, 0.015),
    (0.002, 0.001, 0.0012, 0.010),
    (0.001, 0.0005, 0.0006, 0.005),
    (0.0005, 0.00025, 0.0003, 0.0025),
]
DHS = [0.0, 0.0005, 0.001, 0.002, 0.005]


def probe(regime, hf):
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    Jn = np.array([[float(v) for v in row] for row in J0])
    cond = float(np.linalg.cond(Jn))
    print(f"\n[{regime}] h={hf}: root={np.round(xf,5)} cond={cond:.1f} det={det}")
    for r in RADII:
        res = rigid.krawczyk(regime, h0, x0, r, Y=Y, J0=J0)
        tag = "OK " if res["inclusion"] else "fail"
        print(f"  r={r}: {tag} contract={np.round(res['contraction'],3)} widths={np.round(res['widths'],5)}")
    for dh in DHS:
        h_iv = IV(hf - dh, hf + dh) if dh > 0 else None
        r = (0.003, 0.0015, 0.002, 0.015)
        res = rigid.krawczyk(regime, h0, x0, r, h_iv=h_iv, Y=Y, J0=J0)
        tag = "OK " if res["inclusion"] else "fail"
        print(f"  dh={dh}: {tag} contract={np.round(res['contraction'],3)}")


for reg, hs in [("I", [0.70, 0.72, 0.75, 0.76, 0.77, 0.78, 0.79]),
                ("II", [0.80, 0.85, 0.90, 0.92, 0.95, 0.98, 1.00])]:
    for hf in hs:
        probe(reg, hf)
