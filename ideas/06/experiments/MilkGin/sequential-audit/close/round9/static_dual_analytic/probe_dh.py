# -*- coding: utf-8 -*-
"""R9 探查 6：更大 h 半宽下 Krawczyk 包含（II 档），评估可连续覆盖宽度。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import kkt_mu  # noqa: E402
import rigid  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}

for reg, hs in [("II", [0.80, 0.85, 0.90, 0.95, 1.00]), ("I", [0.76, 0.77, 0.78, 0.79])]:
    for hf in hs:
        xf, _, _ = kkt_mu.numeric_root(reg, hf, GUESSES[reg])
        h0, x0 = rigid.exact_root(hf, xf)
        J0 = rigid.exact_J(reg, h0, x0)
        Y, _ = rigid.exact_inv(J0)
        line = f"[{reg}] h={hf}: "
        for dh in [0.005, 0.01, 0.015, 0.02, 0.03]:
            h_iv = IV(hf - dh, hf + dh)
            r = (0.003, 0.0015, 0.002, 0.015)
            res = rigid.krawczyk(reg, h0, x0, r, h_iv=h_iv, Y=Y, J0=J0)
            line += f"dh={dh}:{'OK' if res['inclusion'] else 'x'}({np.round(res['contraction'],2)}) "
        print(line)
