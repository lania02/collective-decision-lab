# -*- coding: utf-8 -*-
"""R10 冒烟：cert10 两个中心验证。"""
import os, sys
from fractions import Fraction as F
EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)
import cert10  # noqa: E402

for regime, hf in [("I", 0.71), ("II", 0.80), ("I", 0.70)]:
    r = cert10.verify_center_fallback(regime, hf)
    print(f"h={hf} {r['tier']}: incl={r['inclusion']} ch={r['chamber']} ok={r['ok']} "
          f"L0={float(F(r['L0'])):.5f} L1={float(F(r['L1'])):.5f} slack={float(F(r['min_slack'])):+.5f} "
          f"tie={r['n_tie']} above={r['n_above']} indet={r['n_indet']} below={r['n_below']}")
