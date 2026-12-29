# -*- coding: utf-8 -*-
"""R12 探查：q=0 面上 g_q0 是否恒为 0、g_q 在族内最优点的符号（下界方向）。"""
import os, sys
EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)

import sympy as sp  # noqa: E402
import kkt_mu  # noqa: E402

h, t, q0, q, mu = kkt_mu.h, kkt_mu.t, kkt_mu.q0, kkt_mu.q, kkt_mu.mu
for regime in ("I", "II"):
    b = kkt_mu.build(regime)
    gA_q0, gB_q0 = b["gA"][1], b["gB"][1]
    gA_q, gB_q = b["gA"][2], b["gB"][2]
    print(regime, "gA_q0|q=0 =", sp.simplify(gA_q0.subs({q: 0})))
    print(regime, "gB_q0|q=0 =", sp.simplify(gB_q0.subs({q: 0})))
    print(regime, "gA_q|q=0 =", sp.simplify(gA_q.subs({q: 0})))
    print(regime, "gB_q|q=0 =", sp.simplify(gB_q.subs({q: 0})))
