# -*- coding: utf-8 -*-
"""R10 探查 3：dump h=0.80/0.81 最紧策略的中心值/区间/偏移多项式，找 slack 缺口来源。"""
import os, sys
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid, family_r9 as fm, fast_eval, policy_E as pe  # noqa: E402
from ivutil import IV, iev  # noqa: E402
import sympy as sp

GUESSES = {"II": [0.31, 0.05, 0.09, 0.55]}
RADIUS = (0.0005, 0.00025, 0.0003, 0.0025)
DH = 0.005

for hf in [0.80, 0.81]:
    xf, _, _ = kkt_mu.numeric_root("II", hf, GUESSES["II"])
    h0, x0 = rigid.exact_root(hf, xf)
    h_iv = IV(hf - DH, hf + DH)
    fam = fast_eval.optimize(hf)
    Lc = fam["L"]
    entries = fm.enumerate_E_centered(x0, RADIUS, h_iv)
    rows = sorted(entries, key=lambda z: z[2])
    print(f"\n=== h={hf} Lc={Lc:.6f} root={np.round(xf,5)} ===")
    for d, rule, lo, hi in rows[:12]:
        c = float((lo + hi) / 2)
        print(f"  lo={float(lo):.6f} hi={float(hi):.6f} cen={c:.6f} slack={float(lo-Lc):+.6f} "
              f"d={d} rule={rule}")
