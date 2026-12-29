# -*- coding: utf-8 -*-
"""R11 探查：复现 R10 四个 OPEN 中心（0.70/0.75/0.80/0.81），分档盒 dump 最紧非紧策略。

非证书链诊断脚本；结论性判定仍走 cert11 严格链。float 仅候选根/种子/中心对照。
"""
import os, sys
import numpy as np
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
TIERS = {
    "B": ((0.0005, 0.00025, 0.0003, 0.0025), 0.005),
    "C": ((0.0002, 0.0001, 0.00012, 0.001), 0.005),
    "D": ((0.0001, 0.00005, 0.00006, 0.0005), 0.005),
}


def inspect(regime, hf, tier):
    radius, dh = TIERS[tier]
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    fam = fast_eval.optimize(hf)
    entries = fm9.enumerate_E_centered(x0, radius, h_iv)
    # 种子：float 最优活动集
    E, meta = fast_eval.all_E(hf, fam["t"], fam["q0"], fam["q"])
    seed = {meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9}
    seed = {(tuple(d), tuple(int(x) for x in r)) for d, r in seed}
    rows = []
    for d, rule, lo, hi in entries:
        key = (tuple(d), tuple(int(x) for x in rule))
        rows.append((d, rule, lo, hi, key in seed))
    ties = [r for r in rows if r[4]]
    others = [r for r in rows if not r[4]]
    tie_level = min(r[2] for r in ties) if ties else min(r[2] for r in rows)
    nontie = sorted(others, key=lambda z: z[2])
    min_slack = min(r[2] - tie_level for r in others)
    center_slack = min(float(r[2] - fam["L"]) for r in others)
    print(f"  tier {tier}: incl={kr['inclusion']} ch=? L0={float(min(r[2] for r in rows)):.5f} "
          f"strict_min_slack={float(min_slack):+.5f} center_slack={center_slack:+.5f} "
          f"tie={len(ties)}")
    for d, rule, lo, hi, is_tie in nontie[:5]:
        print(f"    lo={float(lo):.6f} hi={float(hi):.6f} slack_lo={float(lo-tie_level):+.6f} "
              f"d={d} rule={rule}")


for hf in [0.70, 0.75, 0.80, 0.81]:
    regime = "II" if hf >= 0.80 else "I"
    fam = fast_eval.optimize(hf)
    print(f"\n=== h={hf} {regime} Lc={fam['L']:.6f} root t={fam['t']:.5f} q0={fam['q0']:.5f} q={fam['q']:.5f}")
    for tier in ("B", "C", "D"):
        inspect(regime, hf, tier)
