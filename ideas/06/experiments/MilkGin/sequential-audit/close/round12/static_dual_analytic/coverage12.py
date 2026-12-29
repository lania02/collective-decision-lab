# -*- coding: utf-8 -*-
"""R12 覆盖扫描：继承 R11 全部中心记录，补算过渡带缺口 h=0.800/0.80125/0.8025/0.80375。

逐档回退（B/C/D/E/F/G/H）；float 仅候选根/活动集种子/中心对照；包含判定、区间端点、
L0 均为 Fraction。写 coverage_r12.json。

R11 已闭合中心记录原样继承（provenance=R11），不重算；新补点 provenance=R12。
"""
import os, sys, json
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R11)

import cert12  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))

# R12 新补点（II 档，填补 h∈[0.800, 0.80375] 盒间隙）
NEW_CENTERS = [0.800, 0.80125, 0.8025, 0.80375]


def load_inherited():
    p = os.path.join(R11, "coverage_r11.json")
    return json.load(open(p, encoding="utf-8"))


def main():
    base = load_inherited()
    out = {"note": "R12 分档盒（B–H，含细 dh G/H）Krawczyk + 腔室 + 中心型枚举 + 严格活动集；"
                   "Fraction 端点；float 仅候选根/种子/中心对照。R11 中心记录原样继承。",
           "tiers": cert12.TIERS, "I": {}, "II": {}}
    for regime in ("I", "II"):
        for hk, v in base[regime].items():
            v = dict(v)
            v["provenance"] = "R11"
            out[regime][hk] = v

    for hf in NEW_CENTERS:
        regime = "II"
        res = cert12.verify_center_fallback(regime, hf)
        res["provenance"] = "R12"
        out[regime][str(hf)] = res
        print(f"h={hf:.4f} {regime} {res['tier']}: incl={res['inclusion']} ch={res['chamber']} "
              f"pres={res['preservation']} L0={float(F(res['L0'])):.5f} "
              f"strict={float(F(res['min_slack'])):+.5f} center={res['center_slack']:+.5f} "
              f"tie={res['n_tie']}", flush=True)

    json.dump(out, open(os.path.join(HERE, "coverage_r12.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
