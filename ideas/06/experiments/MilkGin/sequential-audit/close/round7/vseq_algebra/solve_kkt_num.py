# -*- coding: utf-8 -*-
"""数值求解 KKT 驻点（诊断，非证书）：比较 λ=0 / λ=1 / 自由 λ 三种活跃集假设。"""
import os, sys
import numpy as np
import sympy as sp
from scipy.optimize import root

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS)

FUN = [sp.lambdify(SYMS, eq, "numpy") for eq in EQ] if False else None
EQ = [gA_x, gB_t, gB_s, F_m, F_n, F_V]


def resid(y, free_lam=True, lam_val=None):
    xA_, t_, s_, m_, n_, lam_ = y
    if not free_lam:
        lam_ = lam_val
    vals = [f(xA_, t_, s_, m_, n_, lam_) for f in FUN]
    return vals


def solve(guess, free_lam, lam_val=None, tag=""):
    global FUN
    FUN = [sp.lambdify(SYMS, eq, "numpy") for eq in EQ]
    def f(y):
        return resid(y, free_lam, lam_val)
    sol = root(f, guess, method="hybr", options={"maxfev": 20000, "xtol": 1e-14})
    xA_, t_, s_, m_, n_, lam_ = sol.x
    V = float(E0A.subs({xA: xA_, m: m_, n: n_}))
    V3 = float(E3B.subs({t: t_, s: s_, m: m_, n: n_}))
    print(f"[{tag}] success={sol.success} | x={xA_:.6f} t={t_:.6f} s={s_:.6f} "
          f"m={m_:.6f} n={n_:.6f} lam={lam_:.6f} | E0A={V:.10f} E3B={V3:.10f} "
          f"resid={np.max(np.abs(sol.fun)):.2e}")
    return sol


if __name__ == "__main__":
    guess = [0.064, 0.293, 0.869, 0.0387, 0.598, 0.5]
    solve(guess, True, tag="free lambda")
    solve([0.064, 0.293, 0.869, 0.0387, 0.598, 0.0], False, 0.0, "lambda=0 (B only)")
    solve([0.064, 0.293, 0.869, 0.0387, 0.598, 1.0], False, 1.0, "lambda=1 (A only)")
