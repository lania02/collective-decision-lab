# -*- coding: utf-8 -*-
"""R11 探查：非紧策略 worst 随 dh/半径变化（排除种子紧策略），定位 center_slack 杠杆。"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid  # noqa: E402
import family_r9 as fm9  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
RADII = {"B": (0.0005, 0.00025, 0.0003, 0.0025),
         "D": (0.0001, 0.00005, 0.00006, 0.0005)}


def eval_box(regime, hf, radius, dh):
    xf, _, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    h_iv = IV(hf - dh, hf + dh)
    fam = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, fam["t"], fam["q0"], fam["q"])
    seed = {(tuple(d), tuple(int(x) for x in r)) for d, r in
            (meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9)}
    entries = fm9.enumerate_E_centered(x0, radius, h_iv)
    nontie = [(d, r, lo, hi) for d, r, lo, hi in entries
              if (tuple(d), tuple(int(x) for x in r)) not in seed]
    nontie.sort(key=lambda z: z[2])
    d, r, lo, hi = nontie[0]
    return lo, hi, fam["L"], d, r, xf


for hf in [0.70, 0.75, 0.80, 0.81]:
    regime = "II" if hf >= 0.80 else "I"
    print(f"\n=== h={hf} {regime}")
    for rn, radius in RADII.items():
        for dh in (0.005, 0.0025, 0.00125):
            lo, hi, Lc, d, rule, xf = eval_box(regime, hf, radius, dh)
            cen = (lo + hi) / 2
            print(f"  r={rn} dh={dh}: lo={float(lo):.6f} hi={float(hi):.6f} "
                  f"cen={float(cen):.6f} cen-Lc={float(cen-Lc):+.6f} "
                  f"hw={float((hi-lo)/2):.6f} center_slack={float(lo-Lc):+.6f} "
                  f"d={d} rule={rule}")
