# -*- coding: utf-8 -*-
"""R9 探查 7：有效 y 中心型 vs 粗扩张，非紧 slack。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import family_r9 as fm  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"II": [0.31, 0.05, 0.09, 0.55]}
RADIUS = (0.001, 0.0005, 0.0006, 0.005)

for hf in [0.80, 0.85, 0.90, 0.95, 1.00]:
    xf, _, _ = kkt_mu.numeric_root("II", hf, GUESSES["II"])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J("II", h0, x0); Y, _ = rigid.exact_inv(J0)
    for dh in [0.0, 0.001, 0.005]:
        h_iv = IV(hf - dh, hf + dh) if dh > 0 else IV(h0, h0)
        fam = fast_eval.optimize(hf); Lc = fam["L"]
        for mode, fn in [("crude", fm.enumerate_E), ("cent", fm.enumerate_E_centered)]:
            ent = fn(x0, RADIUS, h_iv)
            ties, nont = fm.classify(ent, Lc)
            sl = [float(lo - Lc) for _, _, lo, _ in nont]
            print(f"h={hf} dh={dh} {mode}: tie={len(ties)} min_nontie={min(sl):+.5f} med={np.median(sl):+.5f}")
    print()
