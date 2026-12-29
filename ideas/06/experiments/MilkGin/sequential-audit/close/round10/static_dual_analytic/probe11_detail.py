# -*- coding: utf-8 -*-
import json, os
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__))
cov = json.load(open(os.path.join(here, "coverage_r10.json"), encoding="utf-8"))
for regime in ["I", "II"]:
    for hk, v in cov[regime].items():
        cc = v["contraction"]
        print(hk, regime, "incl", v["inclusion"], "ch", v["chamber"],
              "contract", [round(float(F(x)), 3) for x in cc],
              "root", [float(F(x)) for x in v["root"]])
