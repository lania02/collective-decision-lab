# -*- coding: utf-8 -*-
"""R12 面支 2×2 系统单点冒烟测试。"""
import os, sys
EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R11)

import fast_eval  # noqa: E402
import switch12  # noqa: E402

for k in [1.690, 1.6955]:
    hf = k - 1
    o = fast_eval.optimize(hf)
    r = switch12.face_krawczyk("I", hf, o["q0"], o["t"], 0.31)
    print(k, "root=", r["root"], "cost=", r["cost"], "incl=", r["inclusion"],
          "F3_q0=", r["F3_q0"], "gA=", r["gA_q0"], "gB=", r["gB_q0"])
