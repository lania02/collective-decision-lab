# -*- coding: utf-8 -*-
import json, os
from fractions import Fraction as F
here = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(here, "relation_r10.json"), encoding="utf-8"))
for r in d["rows"]:
    print(f"h={r['h']} closed={r['closed']} L0={float(F(r['L0'])):.5f} L1={float(F(r['L1'])):.5f} "
          f"psi={float(F(r['psi'])):.5f} L0/psi={float(F(r['ratio_L0_psi'])):.4f} "
          f"L1/psi={float(F(r['ratio_L1_psi'])):.4f}")
