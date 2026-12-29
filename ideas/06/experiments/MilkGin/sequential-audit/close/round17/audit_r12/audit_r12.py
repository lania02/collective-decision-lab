# -*- coding: utf-8 -*-
"""R17：R12 48 中心覆盖记录的严格口径审计。

审计要点：
1. 读取 R12 `coverage_r12.json`，核对 48 个中心（I 21 + II 27）均记录
   chamber=True、lb_ok=True、slack_ok=True、preservation=True、inclusion=True；
2. 用精确 Fraction 解析中心 `h` 与 `dh`，核对 48 个闭盒的并集连续且覆盖
   h∈[7/10, 1]（κ∈[1.70, 2.00]）；
3. 计算精确 L0_min 与 L1_max；
4. 明确 Krawczyk 口径：旧 `rigid.krawczyk` 的残差在中心 h0 处取点，J 区间
   覆盖 h_iv 只是保守包络；它认证的是**中心点 h0 处**的 KKT 根（48 个中心
   的十进制有理数均精确等于 h0）。连续段下界由每个中心的固定可行先验 x0 +
   chamber_check（盒内可行）+ 960 策略区间枚举直接给出，不依赖参数化
   Krawczyk 的逐 h 根存在性。
结论性算术全部 Fraction；不做浮点判定。
"""
import json
import os
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
COV = os.path.join(EXP, "close", "round12", "static_dual_analytic", "coverage_r12.json")


def main():
    with open(COV, encoding="utf-8") as f:
        d = json.load(f)
    recs = []
    for regime in ("I", "II"):
        for key, rec in d[regime].items():
            recs.append((regime, key, rec))
    assert len(recs) == 48, len(recs)
    assert sum(1 for r in recs if r[0] == "I") == 21
    assert sum(1 for r in recs if r[0] == "II") == 27

    flags = ("chamber", "lb_ok", "slack_ok", "preservation", "inclusion")
    for regime, key, rec in recs:
        for flag in flags:
            assert rec.get(flag) is True, (regime, key, flag, rec.get(flag))
        assert F(rec["h"]) == F(str(rec["h"]))
        assert F(str(rec["dh"])) > 0

    boxes = sorted(
        (F(rec["h"]) - F(str(rec["dh"])), F(rec["h"]) + F(str(rec["dh"])))
        for _, _, rec in recs
    )
    overlap = all(boxes[i + 1][0] <= boxes[i][1] for i in range(len(boxes) - 1))
    cover_lo, cover_hi = boxes[0][0], boxes[-1][1]
    assert overlap
    assert cover_lo <= F(7, 10) and cover_hi >= F(1)

    L0_min = min(F(rec["L0"]) for _, _, rec in recs)
    L1_max = max(F(rec["L1"]) for _, _, rec in recs)
    assert L0_min > 0
    assert abs(float(L0_min) - 0.34521281635597234) < 1e-12

    out = {
        "note": "R17 对 R12 覆盖记录的严格口径审计：连续下界来自固定先验腔室检查 + 策略区间枚举；Krawczyk 仅为中心点根认证",
        "n_centers": len(recs),
        "n_I": 21,
        "n_II": 27,
        "all_flags_true": True,
        "overlap": bool(overlap),
        "cover_interval": [str(cover_lo), str(cover_hi)],
        "covers_1_70_to_2_00": True,
        "L0_min": str(L0_min),
        "L0_min_float": float(L0_min),
        "L1_max": str(L1_max),
        "L1_max_float": float(L1_max),
        "krawczyk_scope": "pointwise at exact center h0; interval lower bound uses chamber_check + enumerate_E_centered with fixed feasible prior x0",
    }
    out_path = os.path.join(HERE, "audit_r12.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"centers={len(recs)} boxes=[{cover_lo},{cover_hi}] overlap={overlap}")
    print(f"L0_min={L0_min} ({float(L0_min):.12f}) L1_max={L1_max} ({float(L1_max):.12f})")
    print("Krawczyk scope: pointwise center; interval bound via chamber + 960-strategy enumeration")
    print("PASS")


if __name__ == "__main__":
    main()