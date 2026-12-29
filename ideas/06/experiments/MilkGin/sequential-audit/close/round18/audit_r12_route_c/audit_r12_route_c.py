# -*- coding: utf-8 -*-
"""R18：R12 路线(c) 固定先验 P0 的可行域口径审计。

R12 `local_gap_exact.feasible_world_exact` 检查的是
    r_i - r_j - r_l >= -1
即 floor = 3/5 的固定域（只等价于 D(h) 在 h=1 的特例），并不是参数化
    D(h) = { r in [0,1]^3 : r_i - r_j - r_l >= -h }.
因此它不能证明固定先验 P0 对整条带 [2/3, HHI] 可行。

本脚本用精确 Fraction 复算：
1. 从 R12 落盘记录读取 P0 世界、权重、旧 L 与旧 feasible 标志；
2. 直接对每个 P0 世界求所需最小 h：h_req(r)=max_i (r_j+r_l-r_i)；
3. 核对 h_req = WH = 228/341 > 2/3，且在 h=2/3 时约束违反量为 2/1023；
4. 独立复算 P0 的 lower_bound_exact 与旧 L 一致，并验证旧 P0 证书在
   真实可行区间 [WH, HHI30] 上仍有正余量（只覆盖右段，不含 [2/3, WH)）。

结论：旧"整条带 [2/3,HHI30] 已证"按原文不成立；R18 用分段固定先验
（见 close/round18/piecewise_cover）修复并推进到 ε0=1/28。
"""
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R12 = os.path.join(EXP, "close", "round12", "kstar_struct")
STATIC = os.path.join(EXP, "static")
for p in (STATIC,):
    if p not in sys.path:
        sys.path.insert(0, p)
import certify_static as cs  # noqa: E402

H_START = F(2, 3)
CPR = F(18350080, 166999563)
RAD_LO = F(256173769, 25000000)
RAD_HI = F(1024695077, 100000000)
C5 = F(1, 5)
assert RAD_LO * RAD_LO < 105 < RAD_HI * RAD_HI


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def q_upper(h):
    """q(h)=psi(h)-CPR*(h-h_q)^2 的上界（h>=2/3 时 sqrt(105) 系数为正）。"""
    a0 = psi(h) - CPR * (h * h - F(5, 12) * h + F(65, 288))
    a1 = CPR * (h / 12 - F(5, 288))
    assert a1 > 0
    return a0 + a1 * RAD_HI


def feasible_general(r, h):
    """参数化 D(h) 可行性：坐标在 [0,1] 且 r_i-r_j-r_l >= -h。"""
    if not all(0 <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if r[i] - r[j] - r[l] < -h:
            return False
    return True


def required_h(r):
    """使 r 属于 D(h) 的最小 h（仅坐标约束，不含 [0,1] 边界）。"""
    return max(r[j] + r[l] - r[i] for i in range(3) for j, l in
               [tuple(k for k in range(3) if k != i)])


def legacy_floor_check(r):
    """旧 R12 feasible_world_exact 的逻辑：floor=3/5 等价 r_i-r_j-r_l >= -1。"""
    if not all(0 <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if r[i] - r[j] - r[l] + 1 < 0:
            return False
    return True


def main():
    rec_path = os.path.join(R12, "check_r12_tight.json")
    with open(rec_path, encoding="utf-8") as f:
        d = json.load(f)
    rc = d["route_c"]
    worlds = [[F(x) for x in w] for w in rc["prior"]["worlds"]]
    weights = [F(x) for x in rc["prior"]["weights"]]
    old_L = F(rc["prior"]["L"])
    old_feasible = bool(rc["prior"]["feasible"])
    wh = worlds[0][0]
    tt = worlds[0][1]
    assert wh == F(228, 341) and tt == F(303, 923)
    assert len(worlds) == 3 and weights == [F(1, 3)] * 3
    assert all(w == [worlds[0][0], tt, tt] if i == 0 else True for i, w in enumerate(worlds))

    req_hs = [required_h(w) for w in worlds]
    assert all(x == wh for x in req_hs), req_hs
    legacy_flags = [legacy_floor_check(w) for w in worlds]
    feas_start = [feasible_general(w, H_START) for w in worlds]
    feas_at_wh = [feasible_general(w, wh) for w in worlds]
    # 在 h=2/3 处的最小 slack：min_i (r_i-r_j-r_l+h)
    slacks = []
    for w in worlds:
        for i in range(3):
            j, l = [k for k in range(3) if k != i]
            slacks.append(w[i] - w[j] - w[l] + H_START)
    min_slack = min(slacks)
    violation = -min_slack
    assert violation == wh - H_START == F(2, 1023), violation

    L_re, info_re = cs.lower_bound_exact(worlds, weights)
    assert L_re == old_L, (L_re, old_L)
    Lc = old_L / C5
    assert Lc == F(rc["prior"]["Lc"])
    # 旧的右端余量复核（只证明右段；用更紧的 sqrt(105) 夹逼）
    hhi30_hi = (F(5) + RAD_HI) / 24 + F(1, 30)
    margin_right_upper = Lc - q_upper(hhi30_hi)
    assert margin_right_upper > 0
    # 旧行余量在精确 HHI30 处也确为正（旧代码方向正确），但覆盖从 WH 才开始
    assert old_feasible is True and all(legacy_flags) and not any(feas_start)
    assert all(feas_at_wh)

    out = {
        "note": "R18 对 R12 路线(c) 固定先验 P0 的可行域口径审计；全部 Fraction 精确算术",
        "r12_record": "close/round12/kstar_struct/check_r12_tight.json",
        "old_prior_feasible_flag": old_feasible,
        "legacy_predicate": "r_i - r_j - r_l >= -1  (floor=3/5; equals D(h) only at h=1)",
        "missing_predicate": "r_i - r_j - r_l >= -h  for each h in strip",
        "p0_worlds": [[str(x) for x in w] for w in worlds],
        "p0_weights": [str(x) for x in weights],
        "p0_required_h": str(wh),
        "p0_required_h_float": float(wh),
        "strip_left_endpoint": str(H_START),
        "feasible_at_strip_left": bool(any(feas_start)),
        "feasible_from_wh": bool(all(feas_at_wh)),
        "violation_at_strip_left": str(violation),
        "violation_at_strip_left_float": float(violation),
        "missing_left_interval": [str(H_START), str(wh)],
        "missing_left_interval_length": str(wh - H_START),
        "old_L_matches_recompute": True,
        "old_L": str(old_L),
        "old_Lc": str(Lc),
        "old_Lc_float": float(Lc),
        "old_right_segment": [str(wh), "h_q+1/30"],
        "old_margin_at_hhi30_upper": str(margin_right_upper),
        "old_margin_at_hhi30_upper_float": float(margin_right_upper),
        "old_right_margin_positive": bool(margin_right_upper > 0),
        "defect_confirmed": True,
        "conclusion": ("P0 仅在 h>=WH=228/341 可行；h=2/3 时 (WH,TT,TT) 约束 slack=-2/1023，"
                       "旧证书有效区间为 [WH,HHI30]，不覆盖 [2/3,WH)。R18 分段先验修复整条带并推进到 1/28。")
    }
    out_path = os.path.join(HERE, "audit_r12_route_c.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"R18 route-c audit: old_feasible={old_feasible} requires h>={wh}; "
          f"at h=2/3 violation={violation}; P0 valid only [{wh},HHI30]")
    print(f"P0 L={old_L} L/c={float(Lc):.12f} right margin>0={margin_right_upper > 0} "
          f"({float(margin_right_upper):.6e})")
    print("PASS")


if __name__ == "__main__":
    main()