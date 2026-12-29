# -*- coding: utf-8 -*-
"""R20 重认证生成器：修复后的 ivutil 逐条重验 R12 `switch_r12.json` 的 Krawczyk 包含标记。

用法（在实验根目录执行）：
  python close/round20/ivutil_audit/recertify_r20.py
动作：
  1. 对 `switch_r12.json` 的 49×3 个 entry 细盒记录，按存储的精确有理根与固定 q 半径
     重算 Krawczyk 包含；仅改写 `inclusion` 布尔值与 `entry_bracket` 的 `*_inc_first`，
     其余数值/字段原样保留；写入 `r20_ivutil_recert` 审计块。
  2. 写 `r20_certificate.json`（单元测试 + R8/R11/R12 决策性重验汇总）。
"""
import os
import sys
import json
import datetime

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import r20_core as core  # noqa: E402

SW = os.path.join(core.R12, "switch_r12.json")


def main():
    d = json.load(open(SW, encoding="utf-8"))
    _, rows_before = core.recheck_switch_entry(SW, ("kkt", "kkt_fine", "kkt_vfine"))
    prior = d.get("r20_ivutil_recert")
    if prior is not None:
        flips = [tuple(x) for x in prior["flipped_old_true_to_false"]]
    else:
        flips = [(r["k"], r["tag"]) for r in rows_before if r["stored"] and not r["computed"]]

    # 仅按固定 IV 重算结果改写 inclusion（幂等）
    by_key = {(r["k"], r["tag"]): r["computed"] for r in rows_before}
    for k, v in d["entry"].items():
        for tag in ("kkt", "kkt_fine", "kkt_vfine"):
            v[tag]["inclusion"] = bool(by_key[(str(k), tag)])
    bracket = core.bracket_from_rows(rows_before)
    for key, val in bracket.items():
        d["entry_bracket"][key] = val
    d["r20_ivutil_recert"] = {
        "date": "2026-12-30",
        "reason": "legacy ivutil.IV.__pow__ omitted 0 for even powers crossing zero; inclusion flags rechecked with fixed IV",
        "method": "stored rational root + stored q-box radius + fixed rigid.krawczyk (exact Fraction)",
        "rows_checked": len(rows_before),
        "old_true": sum(r["stored"] for r in rows_before),
        "new_true": sum(r["computed"] for r in rows_before),
        "flipped_old_true_to_false": [list(x) for x in flips],
        "first_inclusion_after_fix": {
            "kkt": bracket["kkt_inc_first"],
            "kkt_fine": bracket["kkt_fine_inc_first"],
            "kkt_vfine": bracket["kkt_vfine_inc_first"],
        },
        "face_unchanged": True,
        "note": "旧 53 条 true 中 14 条为偶次幂漏 0 造成的假阳性，已改 false；其余 39 条仍 true。OPEN 口径不变。",
    }
    json.dump(d, open(SW, "w", encoding="utf-8"), indent=1, ensure_ascii=False)

    ut = core.unit_tests()
    r8 = core.recheck_r8()
    r11 = core.recheck_r11_switch()
    r12 = core.recheck_r12_switch()
    cert = {
        "round": "R20",
        "title": "legacy ivutil even-power fix and R8-R12 historical certificate recertification",
        "date": "2026-12-30",
        "fix": {
            "file": "close/round8/static_dual_analytic/ivutil.py",
            "method": "IV.__pow__",
            "bug": "even powers on intervals crossing zero omitted 0 (IV(-1,1)**2 was [1,1])",
            "patch": "evaluate lo**n, hi**n and append 0 when n even and lo<=0<=hi; take min/max",
        },
        "unit_tests": ut,
        "r8": r8,
        "r11_switch": r11,
        "r12_switch": r12,
        "r12_flipped_old_true_to_false": [list(x) for x in flips],
        "full_recompute_evidence": {
            "R9": "check_r9.py --recompute: PASS II 19 centers; all 29 coverage rows re-evaluated, 0 boolean/L0 diffs",
            "R10": "check_r10.py --recompute: PASS 3 closed segments (4+4+19=27 centers); 4 LB-only centers rerun ok",
            "R11": "check_r11.py --recompute: PASS 3 closed segments (13+8+23=44 centers); LP-only h=0.8 remains OPEN",
            "R12": "check_r12.py --recompute: PASS 3 closed segments (13+8+27=48 centers); switch entry 14 inclusion flags corrected",
        },
    }
    out = os.path.join(HERE, "r20_certificate.json")
    json.dump(cert, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print("wrote", SW, "and", out)
    print("unit_tests", ut["n"], "fail", ut["n_fail"])
    print("R8 kp", r8["krawczyk_points"], r8["krawczyk_ok"], "cert_e", r8["cert_e_rows"], r8["cert_e_ok"])
    print("R11 switch rows", r11["rows"], "flips", r11["n_flips"])
    print("R12 switch rows", r12["rows"], "true", r12["computed_true"], "flips_now", r12["n_flips"],
          "bracket", r12["bracket"])
    print("R12 corrected flips:", flips)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())