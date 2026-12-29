# -*- coding: utf-8 -*-
"""R16：过渡带 h∈[2/3, 7/10] 的静态对偶连续下界（单一有理轨道先验）。

对每个 h∈[2/3, 7/10]，取三个对称世界
    (h, 3/10, 3/10), (3/10, h, 3/10), (3/10, 3/10, h)
各权 1/3（第四世界 (1/10,1/10,1/10) 权 q=0）。
在广义可行域 D(h) = {r∈[0,1]^3 : r_i - r_j - r_l ≥ -h} 中，t=3/10≤h 保证三世界可行。
对 960 个纯策略（6 个设计类对 × 2/3/4 输出上的确定性规则）在区间 h∈[2/3,7/10]
上做精确 Fraction 区间枚举；L0 = min_s lo(E_s) 为对所有 h 一致的严格静态对偶下界。

结论性算术全部 Fraction；不使用浮点做任何判定。
"""
import os
import sys
import json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
R12 = os.path.join(EXP, "close", "round12", "static_dual_analytic")
for p in (EXP, R8, R9, R11, R12):
    if p not in sys.path:
        sys.path.insert(0, p)

import family12 as fm  # noqa: E402
from ivutil import IV  # noqa: E402

H_LO = F(2, 3)
H_HI = F(7, 10)
T0 = F(3, 10)
Q0 = F(1, 10)
Q = F(0)  # 对角世界权重为 0；q0 仅为参数化占位，不进入先验权重


def main():
    h_iv = IV(H_LO, H_HI)
    # 可行域检查：对 (h,t,t)：t≤h（因 3/10 ≤ 2/3），另两坐标约束取等号 -h；
    # (q0,q0,q0)：q0−2q0=−1/10 ≥ −h（h≥2/3>1/10）。
    feas = {
        "t_bounds": [0 <= T0 <= 1, "3/10 in [0,1]"],
        "t_le_h_lo": T0 <= H_LO,
        "orbit_constraints": "t<=h; other two = -h; thus all >= -h",
        "diag_feasible": Q0 - 2 * Q0 >= -H_LO,
        "q_zero_weight": Q == 0,
    }
    assert T0 <= H_LO and 0 <= T0 <= 1 and Q0 - 2 * Q0 >= -H_LO

    x0 = (T0, Q0, Q)
    radius = (F(0), F(0), F(0))
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    assert len(entries) == 960, len(entries)
    L0 = min(lo for _, _, lo, _ in entries)
    L1 = min(hi for _, _, hi, _ in entries)
    tight = min(entries, key=lambda e: e[2])
    assert L0 > 0

    out = {
        "note": "R16 单一有理轨道先验在 h∈[2/3,7/10] 的精确区间对偶下界；Fraction 严格算术",
        "h_interval": [str(H_LO), str(H_HI)],
        "prior": {
            "worlds": [
                ["h", str(T0), str(T0)],
                [str(T0), "h", str(T0)],
                [str(T0), str(T0), "h"],
            ],
            "weights": [str(F(1, 3))] * 3,
            "t0": str(T0), "q0_dummy": str(Q0), "q_weight": str(Q),
        },
        "feasibility": feas,
        "n_strategies": len(entries),
        "L0": str(L0),
        "L0_float": float(L0),
        "L1_float": float(L1),
        "tight_strategy": [list(tight[0]), list(tight[1])],
        "tight_lo_float": float(tight[2]),
        "L0_gt_zero": bool(L0 > 0),
    }
    with open(os.path.join(HERE, "orbit_cover.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"h in [{H_LO}, {H_HI}] t0={T0} q0={Q0} q={Q}")
    print(f"strategies={len(entries)} L0={L0} = {float(L0):.12f}")
    print(f"tight d={tight[0]} rule={tight[1]} lo={float(tight[2]):.12f}")
    print("PASS" if L0 > 0 else "FAIL")


if __name__ == "__main__":
    main()