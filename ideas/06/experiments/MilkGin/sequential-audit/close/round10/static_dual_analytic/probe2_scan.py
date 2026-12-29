# -*- coding: utf-8 -*-
"""R10 探查 2：分档盒扫描 h=0.70..1.00，记录包含/腔室/L0/中心型 slack（float 中心对照）。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import family_r9 as fm  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
TIERS = {
    "A": ((0.001, 0.0005, 0.0006, 0.005), 0.005),
    "B": ((0.0005, 0.00025, 0.0003, 0.0025), 0.005),
    "C": ((0.0002, 0.0001, 0.00012, 0.001), 0.005),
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
    slack = [float(lo - Lc) for _, _, lo, _ in nontie]
    ms = min(slack) if slack else 0.0
    return dict(incl=kr["inclusion"], ch=ok_ch, contract=kr["contraction"],
                Lc=Lc, L0=float(L0), slack=ms, ntie=len(ties), q=x0[2])


for hf in [0.70, 0.72, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.80, 0.81, 0.82, 0.85, 0.90, 1.00]:
    regime = "II" if hf >= 0.80 else "I"
    for tier in ["A", "B", "C"]:
        r = scan(regime, hf, tier)
        print(f"h={hf:.2f} {regime} {tier}: incl={r['incl']} ch={r['ch']} "
              f"q0c={r['contract'][1]:.2f} Lc={r['Lc']:.5f} L0={r['L0']:.5f} "
              f"slack={r['slack']:+.5f} ntie={r['ntie']}")
    print()
