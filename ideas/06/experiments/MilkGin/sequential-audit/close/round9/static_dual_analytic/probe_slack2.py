# -*- coding: utf-8 -*-
"""R9 探查 4：隔离盒上 E_s 区间下界（粗扩张 + 小盒），统计 slack 覆盖与近紧策略。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import policy_E as pe  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV, iev  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}


def eval_box(regime, hf, radius, dh):
    xf, _, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, _ = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh) if dh > 0 else None
    res = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    fam = fast_eval.optimize(hf)
    Lc = fam["L"]
    X = [IV(x0[k] - radius[k], x0[k] + radius[k]) for k in range(3)]
    subs = {rigid.h: (h_iv if h_iv else IV(h0, h0)),
            rigid.kkt_mu.t: X[0], rigid.kkt_mu.q0: X[1], rigid.kkt_mu.q: X[2]}
    lows = []
    for d, rule, e in pe.all_E():
        iv = iev(e, subs)
        lows.append((float(iv.lo), float(iv.hi), d, rule))
    lows.sort()
    slack = [lo - Lc for lo, hi, _, _ in lows]
    n_cert = sum(1 for s in slack[6:] if s >= 0)
    print(f"[{regime}] h={hf} r={radius} dh={dh} incl={res['inclusion']} Lc={Lc:.5f}")
    print(f"   slack>=Lc: {n_cert}/{len(lows)-6}; min_slack={min(slack[6:]):+.5f}; median={np.median(slack[6:]):+.5f}")
    for lo, hi, d, rule in lows[:14]:
        print(f"   lo={lo:.5f} hi={hi:.5f} gap={lo-Lc:+.5f} d={d} rule={rule}")
    return res


for reg, hs, rad, dh in [
    ("II", [0.80, 0.85, 0.90, 0.95, 1.00], (0.001, 0.0005, 0.0006, 0.005), 0.001),
    ("II", [0.85, 0.90, 0.95], (0.0005, 0.00025, 0.0003, 0.0025), 0.0),
    ("I", [0.72, 0.75, 0.76], (0.001, 0.0005, 0.0006, 0.005), 0.0),
]:
    for hf in hs:
        eval_box(reg, hf, rad, dh)
