# -*- coding: utf-8 -*-
"""R11 探查：h=0.80 邻域 0.799/0.801 与跨档 I 根，判断是否有可闭合中心。"""
import os, sys, time
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import cert11  # noqa: E402

for hf, regime in [(0.799, "I"), (0.800, "I"), (0.800, "II"), (0.801, "II")]:
    for tier in ("D", "E", "F"):
        t0 = time.time()
        res = cert11.verify_center(regime, hf, tier)
        print(f"h={hf} {regime} {tier} {time.time()-t0:.1f}s incl={res['inclusion']} "
              f"pres={res['preservation']} strict={float(F(res['min_slack'])):+.5f} "
              f"center={res['center_slack']:+.5f} tie={res['n_tie']} L0={float(F(res['L0'])):.5f}",
              flush=True)
