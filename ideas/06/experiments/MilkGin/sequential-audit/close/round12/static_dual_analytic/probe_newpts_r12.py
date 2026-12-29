# -*- coding: utf-8 -*-
"""R12 探查：新增 II 档补点的 KKT 根 vs 族内连续优化一致性 + 残差。"""
import os, sys
EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9); sys.path.insert(0, R11)

import kkt_mu, fast_eval  # noqa: E402

G = {"II": [0.31, 0.05, 0.09, 0.55]}
for hf in [0.800, 0.80125, 0.8025, 0.80375, 0.805]:
    xf, cost, fun = kkt_mu.numeric_root("II", hf, G["II"])
    o = fast_eval.optimize(hf)
    print(f"h={hf} KKT t={xf[0]:.5f} q0={xf[1]:.5f} q={xf[2]:.5f} mu={xf[3]:.5f} "
          f"cost={cost:.2e} | fam t={o['t']:.5f} q0={o['q0']:.5f} q={o['q']:.5f} "
          f"L={o['L']:.5f} nact={len(o['active'])}", flush=True)
