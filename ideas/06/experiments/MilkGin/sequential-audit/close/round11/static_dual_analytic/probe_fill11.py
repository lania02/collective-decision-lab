# -*- coding: utf-8 -*-
"""R11 探查：桥接补点 0.7525 / 0.8075，及 0.755 在 E 档的 slack。"""
import os, sys, time
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import cert11  # noqa: E402

for hf in [0.7525, 0.755, 0.8075]:
    regime = "II" if hf >= 0.80 else "I"
    for tier in ("E", "F"):
        t0 = time.time()
        res = cert11.verify_center(regime, hf, tier)
        print(f"h={hf} {regime} {tier} {time.time()-t0:.1f}s incl={res['inclusion']} "
              f"pres={res['preservation']} strict={float(F(res['min_slack'])):+.5f} "
              f"center={res['center_slack']:+.5f} tie={res['n_tie']}", flush=True)
