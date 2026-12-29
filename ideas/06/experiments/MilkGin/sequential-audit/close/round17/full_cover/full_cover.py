# -*- coding: utf-8 -*-
"""R17：单一有理先验在整段 h∈[2/3, 1]（κ∈[5/3, 2]）的静态对偶连续下界。

取三个对称世界
    (h, 1/3, 1/3), (1/3, h, 1/3), (1/3, 1/3, h)
各权 1/3（对角世界权重 q=0，q0=0 仅为参数化占位）。
可行性：t=1/3 ≤ h（h≥2/3），三轨道世界在 D(h) 内。
对 960 个纯策略在 h∈[2/3,1] 上做精确 Fraction 区间枚举，
得到整段一致严格下界 L0 = min_s lo(E_s) = 49/162 > 0。
结论性算术全部 Fraction；不使用浮点做任何判定。
"""
import json
import os
import sys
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
H_HI = F(1)
T0 = F(1, 3)
Q0 = F(0)
Q = F(0)


def main():
    h_iv = IV(H_LO, H_HI)
    assert 0 <= T0 <= 1 and 0 <= Q0 <= 1 and 0 <= Q <= 1
    assert T0 <= H_LO and Q0 <= H_LO and Q0 < F(1, 2)
    feas = {
        "t_in_0_1": True,
        "q0_in_0_1": True,
        "q_in_0_1": True,
        "t_le_h_lo": bool(T0 <= H_LO),
        "q0_le_h_lo": bool(Q0 <= H_LO),
        "q0_lt_half": bool(Q0 < F(1, 2)),
        "q_zero_weight": bool(Q == 0),
        "orbit_constraints": "t<=h; other two coordinates equal -h; thus all >= -h",
    }
    x0 = (T0, Q0, Q)
    radius = (F(0), F(0), F(0))
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    assert len(entries) == 960, len(entries)
    L0 = min(lo for _, _, lo, _ in entries)
    L1 = min(hi for _, _, hi, _ in entries)
    tight = [e for e in entries if e[2] == L0]
    assert L0 > 0
    assert L0 == F(49, 162), L0

    out = {
        "note": "R17 单一有理先验在 h∈[2/3,1] 的精确区间对偶下界；Fraction 严格算术；无需 Krawczyk",
        "h_interval": [str(H_LO), str(H_HI)],
        "kappa_interval": ["5/3", "2"],
        "prior": {
            "worlds": [
                ["h", str(T0), str(T0)],
                [str(T0), "h", str(T0)],
                [str(T0), str(T0), "h"],
            ],
            "weights": [str(F(1, 3))] * 3,
            "t0": str(T0),
            "q0_dummy": str(Q0),
            "q_weight": str(Q),
        },
        "feasibility": feas,
        "n_strategies": len(entries),
        "L0": str(L0),
        "L0_float": float(L0),
        "L1_float": float(L1),
        "tight_strategies": [
            [list(d), list(rule), str(lo), str(hi)] for d, rule, lo, hi in tight
        ],
        "L0_gt_zero": bool(L0 > 0),
    }
    with open(os.path.join(HERE, "full_cover.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"h in [{H_LO}, {H_HI}] t0={T0} q0={Q0} q={Q}")
    print(f"strategies={len(entries)} L0={L0} = {float(L0):.12f}")
    print(f"tight d={tight[0][0]} rule={tight[0][1]} count={len(tight)}")
    print("PASS" if L0 > 0 else "FAIL")


if __name__ == "__main__":
    main()
