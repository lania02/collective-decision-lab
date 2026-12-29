# -*- coding: utf-8 -*-
"""R10 覆盖扫描：h=0.70..1.00 步长 0.01，分档回退，写 coverage_r10.json。

float 仅候选根/活动集种子/中心对照；包含判定、区间端点、L0 均为 Fraction。
"""
import os, sys, json
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import cert10  # noqa: E402


def main():
    hs = [round(0.70 + 0.01 * i, 2) for i in range(31)]
    out = {"note": "R10 分档盒 Krawczyk + 腔室 + 中心型枚举 + 严格活动集判定；"
                   "Fraction 端点；float 仅候选根/种子/中心对照。",
           "tiers": cert10.TIERS, "I": {}, "II": {}}
    for hf in hs:
        regime = "II" if hf >= 0.80 else "I"
        res = cert10.verify_center_fallback(regime, hf)
        out[regime][str(hf)] = res
        print(f"h={hf:.2f} {regime} {res['tier']}: incl={res['inclusion']} ch={res['chamber']} "
              f"pres={res['preservation']} L0={float(F(res['L0'])):.5f} "
              f"strict_slack={float(F(res['min_slack'])):+.5f} "
              f"center_slack={res['center_slack']:+.5f} "
              f"tie={res['n_tie']} above={res['n_above']} indet={res['n_indet']} below={res['n_below']}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "coverage_r10.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
