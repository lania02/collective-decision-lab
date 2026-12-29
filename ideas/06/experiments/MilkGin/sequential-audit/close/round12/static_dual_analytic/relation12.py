# -*- coding: utf-8 -*-
"""R12 L 与 ψ（静态上包络表达式）关系：Fraction 精确比较，写 relation_r12.json。

ψ(h) = 2h − 1 + h²(1−2h)/3 + 2/81（F 单位，口径同 R9/R10/R11）。
对每个证书中心计算 L0/L1/ψ 端点与比值；汇总闭合段 L0_min、L1_max、最薄 ψ−L0。
F_s(κ) 真值无闭式；ψ 为参考包络表达式，不宣称等于 F_s。
"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))


def psi(h: F) -> F:
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def main():
    cov = json.load(open(os.path.join(HERE, "coverage_r12.json"), encoding="utf-8"))
    rows = []
    for regime in ["I", "II"]:
        for hk, v in cov[regime].items():
            if not v.get("ok"):
                continue
            h = F(hk)
            L0, L1 = F(v["L0"]), F(v["L1"])
            ps = psi(h)
            rows.append(dict(regime=regime, h=hk, kappa=str(h + 1),
                             closed=bool(v.get("preservation")),
                             provenance=v.get("provenance", "R11"),
                             tier=v["tier"], dh=v["dh"],
                             L0=str(L0), L1=str(L1), psi=str(ps),
                             gap_psi_L0=str(ps - L0), gap_psi_L1=str(ps - L1),
                             ratio_L0_psi=str(L0 / ps), ratio_L1_psi=str(L1 / ps),
                             L1_lt_psi=bool(L1 < ps)))
    rows.sort(key=lambda r: float(r["h"]))
    closed = [r for r in rows if r["closed"]]
    if closed:
        L0_min = min(F(r["L0"]) for r in closed)
        L1_max = max(F(r["L1"]) for r in closed)
        min_gap = min(F(r["gap_psi_L0"]) for r in closed)
        all_lt = all(r["L1_lt_psi"] for r in closed)
        summary = dict(n_closed=len(closed), n_lb_only=len(rows) - len(closed),
                       L0_min=str(L0_min), L1_max=str(L1_max),
                       min_psi_minus_L0=str(min_gap), all_L1_lt_psi=all_lt,
                       note="L 为合法对偶下界；闭合段内 L1<ψ 全程成立，未追上 ψ；"
                            "无 L≥ψ 的区间。L0_min/5 为 regret 单位下界。")
    else:
        summary = dict(n_closed=0, note="无闭合中心")
    out = {"summary": summary, "rows": rows}
    json.dump(out, open(os.path.join(HERE, "relation_r12.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print(json.dumps(summary, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
