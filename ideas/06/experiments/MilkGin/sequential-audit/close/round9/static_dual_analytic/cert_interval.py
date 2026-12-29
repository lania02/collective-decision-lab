# -*- coding: utf-8 -*-
"""从 coverage_r9.json 选最长连续可闭合段，写 cert_interval.json。

通过条件（逐中心）：Krawczyk 包含、腔室、L0>0、中心型非紧 slack ≥ 0。
"""
import os, sys, json
from fractions import Fraction as F

here = os.path.dirname(os.path.abspath(__file__))


def main():
    cov = json.load(open(os.path.join(here, "coverage_r9.json"), encoding="utf-8"))
    out = {"note": "区间证书候选；结论性端点为 Fraction，见 coverage_r9.json / cert_r9 复算。",
           "regimes": {}}

    for regime in ["II", "I"]:
        entries = cov[regime]
        items = sorted(((float(k), v) for k, v in entries.items()), key=lambda z: z[0])
        passing = [(h, v) for h, v in items
                   if v["inclusion"] and v["chamber"]
                   and F(v["L0"]) > 0 and v["min_nontie_slack_cent"] is not None
                   and v["min_nontie_slack_cent"] >= 0]
        # 最长连续段（步长 0.01 容差）
        runs, cur = [], []
        for h, v in passing:
            if cur and abs(h - cur[-1][0]) > 0.0101:
                runs.append(cur); cur = []
            cur.append((h, v))
        if cur:
            runs.append(cur)
        runs.sort(key=lambda r: -len(r))
        best = runs[0] if runs else []
        if best:
            hs = [h for h, _ in best]
            L0_min = min(F(v["L0"]) for _, v in best)
            out["regimes"][regime] = dict(
                h_lo=hs[0], h_hi=hs[-1], k_lo=hs[0] + 1, k_hi=hs[-1] + 1,
                centers=hs, n_centers=len(hs),
                L0_min=str(L0_min), regret_lb=str(L0_min / 5),
                min_slack=min(v["min_nontie_slack_cent"] for _, v in best),
            )
        else:
            out["regimes"][regime] = dict(closed=False)

    json.dump(out, open(os.path.join(here, "cert_interval.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
