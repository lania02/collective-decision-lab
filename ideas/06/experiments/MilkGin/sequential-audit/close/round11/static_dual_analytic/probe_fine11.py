# -*- coding: utf-8 -*-
"""R11 探查：细 dh 档回退复测过渡带中心 + 0.795/0.805 候选。"""
import os, sys, time
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import cert11  # noqa: E402

for hf in [0.70, 0.75, 0.795, 0.80, 0.805, 0.81]:
    regime = "II" if hf >= 0.80 else "I"
    t0 = time.time()
    res = cert11.verify_center_fallback(regime, hf)
    print(f"h={hf} {regime} {res['tier']} {time.time()-t0:.1f}s incl={res['inclusion']} "
          f"ch={res['chamber']} ok={res['ok']} pres={res['preservation']} "
          f"L0={float(F(res['L0'])):.5f} strict={float(F(res['min_slack'])):+.5f} "
          f"center={res['center_slack']:+.5f} tie={res['n_tie']}", flush=True)
