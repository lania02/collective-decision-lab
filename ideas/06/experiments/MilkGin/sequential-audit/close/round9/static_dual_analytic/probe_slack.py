# -*- coding: utf-8 -*-
"""R9 探查 2：各样本 top-20 策略 slack（中心 float），定位近紧策略族与最小中心 gap。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import fast_eval  # noqa: E402

for reg, hf in [("I", 0.70), ("I", 0.74), ("I", 0.75), ("I", 0.76),
                 ("I", 0.77), ("I", 0.78), ("II", 0.80), ("II", 0.85),
                 ("II", 0.90), ("II", 0.95), ("II", 1.00)]:
    fam = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, fam["t"], fam["q0"], fam["q"])
    order = np.argsort(E)
    L = E.min()
    print(f"\n[{reg}] h={hf} L={L:.6f} q0={fam['q0']:.5f} q={fam['q']:.5f}")
    for i in order[:20]:
        (d, rule) = meta[i]
        print(f"   E={E[i]:.6f} gap={E[i]-L:+.5f} d={d} rule={rule}")
