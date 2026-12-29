# -*- coding: utf-8 -*-
"""R11 覆盖扫描：过渡带细网格 h=0.700..0.820 步长 0.005，尾部 0.83..1.00 步长 0.01。

逐档回退（B/C/D/E/F）；float 仅候选根/活动集种子/中心对照；包含判定、区间端点、
L0 均为 Fraction。写 coverage_r11.json。
"""
import os, sys, json
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import cert11  # noqa: E402


def grid():
    trans = [round(0.700 + 0.005 * i, 3) for i in range(25)]   # 0.700 .. 0.820
    trans += [0.7525, 0.8075]                                   # 细 dh 档桥接补点
    tail = [round(0.83 + 0.01 * i, 2) for i in range(18)]       # 0.83 .. 1.00
    return trans + tail


def main():
    out = {"note": "R11 分档盒（含细 dh E/F）Krawczyk + 腔室 + 中心型枚举 + 严格活动集；"
                   "Fraction 端点；float 仅候选根/种子/中心对照。",
           "tiers": cert11.TIERS, "I": {}, "II": {}}
    for hf in grid():
        regime = "II" if hf >= 0.80 else "I"
        res = cert11.verify_center_fallback(regime, hf)
        out[regime][str(hf)] = res
        print(f"h={hf:.3f} {regime} {res['tier']}: incl={res['inclusion']} ch={res['chamber']} "
              f"pres={res['preservation']} L0={float(F(res['L0'])):.5f} "
              f"strict={float(F(res['min_slack'])):+.5f} center={res['center_slack']:+.5f} "
              f"tie={res['n_tie']}", flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "coverage_r11.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
