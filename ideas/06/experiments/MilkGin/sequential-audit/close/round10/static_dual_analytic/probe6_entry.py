# -*- coding: utf-8 -*-
"""R10 探查 6：h=0.70 最紧策略 + entry 附近 KKT 根 q 区间符号。"""
import os, sys
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid, family_r9 as fm, fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63]}
RADIUS = (0.0002, 0.0001, 0.00012, 0.001)
DH = 0.005

# h=0.70 worst
hf = 0.70
xf, _, _ = kkt_mu.numeric_root("I", hf, GUESSES["I"])
h0, x0 = rigid.exact_root(hf, xf)
h_iv = IV(hf - DH, hf + DH)
fam = fast_eval.optimize(hf)
Lc = fam["L"]
entries = fm.enumerate_E_centered(x0, RADIUS, h_iv)
rows = sorted(entries, key=lambda z: z[2])
print(f"h=0.70 Lc={Lc:.6f} root={np.round(xf,5)}")
for d, rule, lo, hi in rows[:10]:
    print(f"  lo={float(lo):.6f} hi={float(hi):.6f} cen={float((lo+hi)/2):.6f} "
          f"slack={float(lo-Lc):+.6f} d={d} rule={rule}")

print("\n== entry 附近 KKT I 根 q 中心值 ==")
for k in np.arange(1.690, 1.702, 0.002):
    hf = k - 1
    xf, cost, _ = kkt_mu.numeric_root("I", hf, GUESSES["I"])
    print(f"κ={k:.3f} h={hf:.3f} root q={xf[2]:.5f} q0={xf[1]:.5f} t={xf[0]:.5f} cost={cost:.2e}")
