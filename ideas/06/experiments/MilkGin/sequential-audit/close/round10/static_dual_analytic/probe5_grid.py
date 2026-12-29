# -*- coding: utf-8 -*-
"""R10 探查 5：补点 h=0.71/0.73、紧盒 tier D、entry/switch 细网格数值行为。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid, family_r9 as fm, fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
TIERS = {
    "B": ((0.0005, 0.00025, 0.0003, 0.0025), 0.005),
    "C": ((0.0002, 0.0001, 0.00012, 0.001), 0.005),
    "D": ((0.0001, 0.00005, 0.00006, 0.0005), 0.005),
}


def scan(regime, hf, tier):
    radius, dh = TIERS[tier]
    xf, _, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, _ = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    ok_ch, _, _ = fm.chamber_check(x0, radius, h_iv)
    fam = fast_eval.optimize(hf)
    Lc = fam["L"]
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    ties, nontie = fm.classify(entries, Lc)
    L0 = fm.lower_bound(entries)
    slack = min(float(lo - Lc) for _, _, lo, _ in nontie) if nontie else 0.0
    return kr["inclusion"], ok_ch, kr["contraction"], Lc, float(L0), slack, len(ties)


print("== 补点 + tier D ==")
for hf in [0.71, 0.73, 0.80, 0.81]:
    regime = "II" if hf >= 0.80 else "I"
    for tier in ["B", "C", "D"]:
        incl, ch, cc, Lc, L0, slack, nt = scan(regime, hf, tier)
        print(f"h={hf:.2f} {regime} {tier}: incl={incl} ch={ch} q0c={cc[1]:.2f} "
              f"Lc={Lc:.5f} L0={L0:.5f} slack={slack:+.5f} ntie={nt}")

print("\n== entry 细网格（fast_eval q） ==")
for k in np.arange(1.690, 1.702, 0.001):
    o = fast_eval.optimize(k - 1)
    print(f"κ={k:.3f} h={k-1:.3f} q={o['q']:.5f} q0={o['q0']:.5f} L={o['L']:.5f}")
