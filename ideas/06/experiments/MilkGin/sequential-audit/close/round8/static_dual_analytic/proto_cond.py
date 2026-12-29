# -*- coding: utf-8 -*-
"""原型：数值评估 KKT 系统 Jacobian 条件数与 Krawczyk 可行性（float，非证书）。"""
import os, sys
import numpy as np
import sympy as sp

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, R7)
import elim_report as er  # noqa: E402

h, t, q0, q = sp.symbols("h t q0 q", real=True)
XV = (t, q0, q)


def numeric_root(regime, hf):
    sol = er.solve_system(regime, hf)
    return sol["x"]


def G_list(regime):
    a = er.build(regime)
    return [a["diff"], er.strip_trivial(a["minors"][0]), er.strip_trivial(a["minors"][1])]


def jacobian_num(regime, x, hf):
    G = G_list(regime)
    J = np.zeros((3, 3))
    subs = {h: hf}
    for i, gi in enumerate(G):
        for j, v in enumerate(XV):
            J[i, j] = float(sp.diff(gi, v).subs(subs).subs({t: x[0], q0: x[1], q: x[2]}))
    return J


def g_num(regime, x, hf):
    G = G_list(regime)
    subs = {h: hf, t: x[0], q0: x[1], q: x[2]}
    return np.array([float(g.subs(subs)) for g in G])


for regime, hs in [("I", [0.70, 0.72, 0.75, 0.76]), ("II", [0.80, 0.85, 0.90, 1.0])]:
    for hf in hs:
        x = numeric_root(regime, hf)
        J = jacobian_num(regime, x, hf)
        try:
            Y = np.linalg.inv(J)
            IYJ = np.eye(3) - Y @ J
            g = g_num(regime, x, hf)
            print(f"[{regime}] h={hf}: cond(J)={np.linalg.cond(J):.2e} "
                  f"||I-YJ||={np.linalg.norm(IYJ):.2e} ||G(x0)||={np.linalg.norm(g):.2e}")
        except np.linalg.LinAlgError:
            print(f"[{regime}] h={hf}: J singular")
