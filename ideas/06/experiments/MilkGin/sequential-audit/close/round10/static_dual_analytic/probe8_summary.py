# -*- coding: utf-8 -*-
import json, os
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__))
cov = json.load(open(os.path.join(here, "coverage_r10.json"), encoding="utf-8"))
for regime in ["I", "II"]:
    print(f"== {regime} ==")
    for hk, v in cov[regime].items():
        print(f"h={hk} incl={v['inclusion']} ch={v['chamber']} ok={v['ok']} "
              f"pres={v['preservation']} L0={float(F(v['L0'])):.5f} "
              f"strict={float(F(v['min_slack'])):+.5f} cslack={v['center_slack']:+.5f} "
              f"tie={v['n_tie']} indet={v['n_indet']} below={v['n_below']} tier={v['tier']}")
