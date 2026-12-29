# -*- coding: utf-8 -*-
import os, json
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__))
j = json.load(open(os.path.join(here, "coverage_r9.json"), encoding="utf-8"))
for reg in ["II", "I"]:
    print("==", reg)
    for k, v in sorted(j[reg].items(), key=lambda z: float(z[0])):
        c = v["contraction"]
        sl = v["min_nontie_slack_cent"]
        print(f"h={k} incl={v['inclusion']} contract=({c[0]:.2f},{c[1]:.2f},{c[2]:.2f},{c[3]:.2f}) "
              f"slack={None if sl is None else round(sl,5)} L0={round(float(F(v['L0'])),5)}")
