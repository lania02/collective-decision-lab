# -*- coding: utf-8 -*-
"""R12 探查：κ_entry 邻域 KKT 根 vs 族内连续优化，定位 q=0 边界支。"""
import os, sys
EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9); sys.path.insert(0, R11)

import kkt_mu, rigid, fast_eval  # noqa: E402

G = {"I": [0.30, 0.07, 0.045, 0.63]}

for k in [1.690, 1.694, 1.695, 1.6955, 1.696, 1.6965, 1.697, 1.6975, 1.6985, 1.700]:
    hf = k - 1
    xf, cost, fun = kkt_mu.numeric_root("I", hf, G["I"])
    o = fast_eval.optimize(hf)
    print(f"k={k} h={hf:.4f} KKT t={xf[0]:.5f} q0={xf[1]:.5f} q={xf[2]:.5f} "
          f"mu={xf[3]:.5f} cost={cost:.2e} | fam t={o['t']:.5f} q0={o['q0']:.5f} "
          f"q={o['q']:.5f} L={o['L']:.5f} nact={len(o['active'])}", flush=True)
