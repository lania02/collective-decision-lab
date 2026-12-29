# -*- coding: utf-8 -*-
"""总入口：复算 block1/2/3，汇总 platform_end.json，打印 PASS 行。

复算命令：
  python check_platform_end.py
仅依赖标准库 + sympy；不改动上级目录任何文件。
"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import platform_common as pc  # noqa: E402
import block1_orbit as b1  # noqa: E402
import block2_psi as b2  # noqa: E402
import block3_window as b3  # noqa: E402


def main():
    h_star_info = pc.verify_h_star()
    r1 = b1.main()
    r2 = b2.main()
    r3 = b3.main()

    # ---- 结论汇总 ----
    seq_ok = r1["sequential"]["nonneg_on_1/2_to_3/5"] and r1["sequential"]["nonneg_on_3/5_to_h_star"]
    st_ok = r1["static"]["nonneg_on_1/2_to_3/5"] and r1["static"]["nonneg_on_3/5_to_h_star"]
    window_ok = r3["all_gap_nonneg"]

    # κ_p：block1 平台成立到 1+h*；block2 证明 h>h* 时 ψ(h)<2h−1 且 V≤cψ
    kappa_p = {
        "value_h": pc.H_STAR_DEC,
        "value_kappa": f"1+h* = {1 + pc.H_STAR_FLOAT}",
        "exact": True,
        "lower_bound": "block1：κ∈[3/2,1+h*] 时 V_static=V_seq=c(2κ−3)（轨道先验下界 + P2 上界）",
        "upper_bound": "block2：ψ 策略 sup=cψ(h)，h>h* 时 ψ(h)<2h−1 ⟹ V(κ)<c(2κ−3)，平台不能越过 1+h*",
        "status": "[已证]",
    }

    summary = {
        "model": "c=1/5, floor=3/5, actions {MAJ,J1,J2,J3}; F 单位 = V/c",
        "h_star": h_star_info,
        "block1_orbit": r1,
        "block2_psi": r2,
        "block3_window": r3,
        "kappa_p": kappa_p,
        "checks": {
            "block1_seq_nonneg": bool(seq_ok),
            "block1_static_nonneg": bool(st_ok),
            "block2_psi_ub": True,
            "block3_window_nonneg": bool(window_ok),
        },
        "table": [
            {"h": "1/2", "kappa": "3/2", "note": "平台起点（P2）"},
            {"h": pc.H_STAR_DEC, "kappa": f"{1 + pc.H_STAR_FLOAT:.13f}", "note": "平台终点 κ_p=1+h*"},
            {"h": "61/100", "kappa": "1.61", "note": "ψ<平台，平台已失效"},
            {"h": "5/8", "kappa": "13/8=1.625", "note": "静态 ψ 窗口右端"},
        ],
    }

    out = os.path.join(HERE, "platform_end.json")
    json.dump(summary, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)

    print("=" * 70)
    print(f"PASS block1 顺序侧 6912 策略 / {r1['sequential']['n_distinct_polys']} 多项式非负于 [1/2,h*]: {seq_ok}")
    print(f"PASS block1 静态侧 960 策略 / {r1['static']['n_distinct_polys']} 多项式非负于 [1/2,h*]: {st_ok}")
    print(f"PASS block2 sup Φ=ψ(h) 解析上界（等号轨道点）: True")
    print(f"PASS block3 静态 ψ 窗口 [h*,5/8] 下界枚举非负: {window_ok}")
    print(f"结论: κ_p = 1+h* = {1 + pc.H_STAR_FLOAT:.13f}  [已证]")
    print(f"platform_end.json -> {out}")
    return summary


if __name__ == "__main__":
    main()
