# -*- coding: utf-8 -*-
"""R11 探查：单中心计时 + 细网格候选诊断（复用 R10 cert10 判定口径）。"""
import os, sys, time
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R10 = os.path.join(EXP, "close", "round10", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9); sys.path.insert(0, R10)

import cert10  # noqa: E402

for hf in [0.71, 0.80]:
    t0 = time.time()
    res = cert10.verify_center("I" if hf < 0.8 else "II", hf, tier="B")
    print(f"h={hf}: {time.time()-t0:.1f}s ok={res['ok']} pres={res['preservation']} "
          f"L0={float(F(res['L0'])):.5f} strict={float(F(res['min_slack'])):+.5f} "
          f"center={res['center_slack']:+.5f} tie={res['n_tie']}")
