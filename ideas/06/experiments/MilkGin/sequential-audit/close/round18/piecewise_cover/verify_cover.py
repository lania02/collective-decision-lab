# -*- coding: utf-8 -*-
"""R18 严格证书：ε0=1/28 条带 [2/3, HHI] 的分段固定有理先验覆盖。

证明链（全部 Fraction 严格算术，不使用浮点判定）：

1. 顺序侧上界（R11/R12 已证，同一组 R9 B&B 常数）：
   q(h) := ψ(h) - c_proof·(h-h_q)^2,
   c_proof = 18350080/166999563, h_q = (5+√105)/24.
   本脚本精确核对适用条件（margin_A/B>0, w<1）并验证 q 在
   [2/3, END] 上单调增（q''<0 且 q'(END)>0，Q(√105) 用紧有理夹逼）。
2. 对每段 [a,b]⊂[2/3,END] 与先验世界 (a,t,t) 三排列各权 1/3：
   因 0≤t≤a≤1 且 h≥a，三世界在整段 D(h) 内；
   lower_bound_exact 枚举全部 960 个纯静态策略得精确 L(a,t)，
   静态下界 F_s(h)≥L/c（c=1/5）。若 L/c > q_upper(b)（精确有理数），
   则由 q 单调增，对 h∈[a,b] 有 gap_F≥L/c−q(h)≥L/c−q(b)>0。
3. 首段 a=2/3、末段 b=END=67101/100000，相邻段首尾相接，且
   HHI = h_q+1/28 < (5+RAD_HI)/24+1/28 < END，故 [2/3,HHI] 全被覆盖。

证书由 verify_cover.py 读取 cover_segments.json 后重算并写入 certificate.json。
"""
import json
import os
import sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
STATIC = os.path.join(EXP, "static")
if STATIC not in sys.path:
    sys.path.insert(0, STATIC)
import certify_static as cs  # noqa: E402

H_START = F(2, 3)
EPS0 = F(1, 28)
H_END = F(67101, 100000)
CPR = F(18350080, 166999563)
C5 = F(1, 5)
RAD_LO = F(256173769, 25000000)
RAD_HI = F(1024695077, 100000000)
L_M = F(1751, 3072)
L_UV = F(829, 3072)
D_U = F(19, 192)
assert RAD_LO * RAD_LO < 105 < RAD_HI * RAD_HI


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def q_parts(h):
    a0 = psi(h) - CPR * (h * h - F(5, 12) * h + F(65, 288))
    a1 = CPR * (h / 12 - F(5, 288))
    return a0, a1


def q_upper(h):
    a0, a1 = q_parts(h)
    assert a1 > 0, h
    return a0 + a1 * RAD_HI


def q_prime_lower(h):
    """q'(h) 的严格下界（a1=CPR/12>0，√105 取下界）。"""
    a0 = 2 + 2 * h / 3 - 2 * h * h - 2 * CPR * h + 5 * CPR / 12
    a1 = CPR / 12
    return a0 + a1 * RAD_LO


def q_pp(h):
    return F(2, 3) - 4 * h - 2 * CPR


def gprime(h):
    return -2 * h * h + 2 * h / 3 + 2


def main():
    data_path = os.path.join(HERE, "cover_segments.json")
    with open(data_path, encoding="utf-8") as f:
        data = json.load(f)
    assert F(data["eps0"]) == EPS0
    assert F(data["h_start"]) == H_START
    assert F(data["h_end"]) == H_END
    assert F(data["rad_lo"]) == RAD_LO and F(data["rad_hi"]) == RAD_HI
    assert F(data["c_proof"]) == CPR and F(data["c"]) == C5

    # ---- 条件 1：q 单调增与 HHI 覆盖 ----
    qpp_start = q_pp(H_START)
    qpp_end = q_pp(H_END)
    qp_end_lower = q_prime_lower(H_END)
    assert qpp_start < 0 and qpp_end < 0
    # q''(h)=2/3-2CPR-4h 严格递减，故 h>=2/3 时 q''<0；q' 递减，最小值在 END
    assert qp_end_lower > 0
    hhi_upper = (F(5) + RAD_HI) / 24 + EPS0
    assert hhi_upper < H_END

    # 顺序侧 B&B 常数适用条件（R12 同一组 L_M, L_uv, D_U）
    # α = κ1/(9 L_uv^2) = (√105/27)/(9 L_uv^2)
    alpha_coeff = F(1, 27) / (9 * L_UV * L_UV)
    alpha_hi = alpha_coeff * RAD_HI
    margin_B_lower = gprime(H_END) - alpha_hi * EPS0 * L_M
    # M0 = ψ(h_q)-1/27 的下界：h_q≥(5+RAD_LO)/24，且 ψ' 在夹逼区间两端为正
    hq_lo = (F(5) + RAD_LO) / 24
    hq_hi = (F(5) + RAD_HI) / 24
    psi_prime = lambda x: 2 + 2 * x / 3 - 2 * x * x  # noqa: E731
    assert psi_prime(hq_lo) > 0 and psi_prime(hq_hi) > 0
    M0_lower = psi(hq_lo) - F(1, 27)
    margin_A_lower = M0_lower - alpha_hi * EPS0 * D_U
    w_max_upper = alpha_hi * EPS0
    assert margin_A_lower > 0 and margin_B_lower > 0 and w_max_upper < 1

    # ---- 条件 2/3：逐段精确复算 ----
    segs_in = data["segments"]
    assert len(segs_in) == data["n_segments"] and len(segs_in) > 0
    prev_b = None
    verified = []
    min_margin = None
    worst_idx = None
    for seg in segs_in:
        a, b, t = F(seg["a"]), F(seg["b"]), F(seg["t"])
        assert H_START <= a < b <= H_END
        if prev_b is None:
            assert a == H_START
        else:
            assert a == prev_b, (a, prev_b)
        prev_b = b
        assert 0 <= t <= a <= 1
        worlds = [[a, t, t], [t, a, t], [t, t, a]]
        weights = [F(1, 3)] * 3
        L, info = cs.lower_bound_exact(worlds, weights)
        assert L == F(seg["L"]), (seg["index"], L, seg["L"])
        Lc = L / C5
        assert Lc == F(seg["Lc"])
        assert list(info[0]) == seg["best_design"] and list(info[1]) == seg["best_rule"]
        m = Lc - q_upper(b)
        assert m == F(seg["margin_lower"])
        assert m > 0, (seg["index"], a, b, t, m)
        if min_margin is None or m < min_margin:
            min_margin = m
            worst_idx = seg["index"]
        verified.append(dict(
            index=seg["index"],
            a=str(a), b=str(b), t=str(t),
            L=str(L), Lc=str(Lc),
            best_design=list(info[0]), best_rule=list(info[1]),
            margin_lower=str(m), margin_lower_float=float(m),
        ))
    assert prev_b == H_END
    assert min_margin is not None and min_margin > 0

    out = {
        "note": ("R18 ε0=1/28 分段固定有理先验严格证书：每段 [a,b] 先验 (a,t,t) 三排列权 1/3，"
                 "q 单调增，L/c>q_upper(b) 精确为正；覆盖 [2/3,END]⊃[2/3,HHI]。"),
        "eps0": str(EPS0),
        "h_start": str(H_START), "h_end": str(H_END),
        "hhi_upper_bound": str(hhi_upper),
        "hhi_upper_bound_float": float(hhi_upper),
        "rad_lo": str(RAD_LO), "rad_hi": str(RAD_HI),
        "rad_square_ok": bool(RAD_LO ** 2 < 105 < RAD_HI ** 2),
        "c": str(C5), "c_proof": str(CPR),
        "q_monotonicity": {
            "q_pp_at_start": str(qpp_start),
            "q_pp_at_end": str(qpp_end),
            "q_pp_negative": bool(qpp_start < 0 and qpp_end < 0),
            "q_prime_lower_at_end": str(qp_end_lower),
            "q_prime_lower_at_end_float": float(qp_end_lower),
            "q_prime_positive": bool(qp_end_lower > 0),
        },
        "sequential_applicability": {
            "L_M": str(L_M), "L_uv": str(L_UV), "D_U": str(D_U),
            "margin_A_lower": str(margin_A_lower),
            "margin_A_lower_float": float(margin_A_lower),
            "margin_B_lower": str(margin_B_lower),
            "margin_B_lower_float": float(margin_B_lower),
            "w_max_upper": str(w_max_upper),
            "w_max_upper_float": float(w_max_upper),
            "all_positive": True,
        },
        "n_segments": len(verified),
        "n_strategies_per_segment": 960,
        "range_covered": [str(H_START), str(H_END)],
        "range_contains_hhi": bool(hhi_upper < H_END),
        "min_margin": str(min_margin),
        "min_margin_float": float(min_margin),
        "worst_segment": worst_idx,
        "segments": verified,
        "all_pass": True,
    }
    out_path = os.path.join(HERE, "certificate.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"R18 piecewise cover: segments={len(verified)} "
          f"range=[{H_START},{H_END}] hhi_upper={hhi_upper}")
    print(f"min_margin={min_margin} ({float(min_margin):.12e}) "
          f"at segment #{worst_idx}; q'>=0; 960 strategies/segment")
    print("PASS")


if __name__ == "__main__":
    main()