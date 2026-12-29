# -*- coding: utf-8 -*-
"""R8 KKT 系统封装：G=(F0,M12,M13) 符号式、Jacobian、数值根、区间求值。"""
import os, sys
import numpy as np
import sympy as sp

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, R7)
import elim_report as er  # noqa: E402

h, t, q0, q = sp.symbols("h t q0 q", real=True)
XV = (t, q0, q)


def G_list(regime):
    a = er.build(regime)
    return [a["diff"], er.strip_trivial(a["minors"][0]), er.strip_trivial(a["minors"][1])]


def J_list(regime):
    G = G_list(regime)
    return [[sp.diff(g, v) for v in XV] for g in G]


def numeric_root(regime, hf):
    sol = er.solve_system(regime, hf)
    return [float(v) for v in sol["x"]], sol


def g_num(regime, x, hf):
    G = G_list(regime)
    subs = {h: hf, t: x[0], q0: x[1], q: x[2]}
    return np.array([float(g.subs(subs)) for g in G])


def j_num(regime, x, hf):
    J = J_list(regime)
    out = np.zeros((3, 3))
    for i in range(3):
        for j in range(3):
            out[i, j] = float(J[i][j].subs({h: hf, t: x[0], q0: x[1], q: x[2]}))
    return out
