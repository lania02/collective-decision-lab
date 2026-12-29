# -*- coding: utf-8 -*-
"""R18 候选生成器：ε0=1/28 条带上的分段固定有理先验（数值定位 t，精确落盘）。

目标：对 [2/3, END=67101/100000] 逐段选取有理先验三世界
    (a,t,t), (t,a,t), (t,t,a), 各权 1/3,
其中 a=左端点、t 为数值搜索后舍入到 1e-6 的有理数。因 t<=a 且 h>=a，
三世界对整段 h∈[a,b] 均在 D(h) 内（见 verify_cover.py 的精确检查）。

本脚本只负责候选定位与落盘 `cover_segments.json`；所有进入结论链的
算术都在 verify_cover.py 中重新用 Fraction 复算，scipy 不进入证明链。
"""
import json
import math
import os
import sys
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
STATIC = os.path.join(EXP, "static")
for p in (R8, STATIC):
    if p not in sys.path:
        sys.path.insert(0, p)

import certify_static as cs  # noqa: E402
import fast_eval as fe  # noqa: E402
from scipy.optimize import minimize_scalar  # noqa: E402

H_START = F(2, 3)
EPS0 = F(1, 28)
H_END = F(67101, 100000)
CPR = F(18350080, 166999563)
RAD_LO = F(256173769, 25000000)
RAD_HI = F(1024695077, 100000000)
C5 = F(1, 5)
G = 100000
assert RAD_LO * RAD_LO < 105 < RAD_HI * RAD_HI
HHI_UPPER = (F(5) + RAD_HI) / 24 + EPS0
assert HHI_UPPER < H_END


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def q_upper(h):
    a0 = psi(h) - CPR * (h * h - F(5, 12) * h + F(65, 288))
    a1 = CPR * (h / 12 - F(5, 288))
    if a1 <= 0:
        return a0 + a1 * RAD_LO
    return a0 + a1 * RAD_HI


def margin(Lc, h):
    return Lc - q_upper(h)


def choose_t(a):
    def f(t):
        E, _ = fe.all_E(float(a), float(t), 0.0, 0.0)
        return -float(E.min())
    res = minimize_scalar(f, bounds=(0.25, 0.4), method="bounded",
                          options={"xatol": 1e-12})
    t = F(round(float(res.x) * 10 ** 6), 10 ** 6)
    if not (0 <= t <= a <= 1):
        raise AssertionError((a, t))
    return t


def exact_lower(a, t):
    worlds = [[a, t, t], [t, a, t], [t, t, a]]
    L, info = cs.lower_bound_exact(worlds, [F(1, 3)] * 3)
    return L, info


def max_covered_grid(Lc, a):
    """返回 G 网格上使 margin>0 的最大 b（b>a），若 END 可行则直接返回 END。"""
    if margin(Lc, H_END) > 0:
        return H_END
    k_lo = int(math.floor(float(a) * G)) + 1
    k_hi = int(math.floor(float(H_END) * G))
    if margin(Lc, F(k_lo, G)) <= 0:
        raise RuntimeError(f"grid too coarse at a={a}")
    lo, hi = k_lo, k_hi
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if margin(Lc, F(mid, G)) > 0:
            lo = mid
        else:
            hi = mid - 1
    b = F(lo, G)
    if b >= H_END:
        b = H_END
    while margin(Lc, b) <= 0:
        lo -= 1
        b = F(lo, G)
    while b + F(1, G) <= H_END and margin(Lc, b + F(1, G)) > 0:
        b += F(1, G)
    return b


def main():
    t0 = time.time()
    a = H_START
    segments = []
    while a < H_END:
        t = choose_t(a)
        L, info = exact_lower(a, t)
        Lc = L / C5
        if margin(Lc, a) <= 0:
            raise RuntimeError(f"negative margin at segment start a={a}, t={t}")
        b = max_covered_grid(Lc, a)
        if b <= a:
            raise RuntimeError(f"cannot extend segment from a={a}")
        m = margin(Lc, b)
        segments.append(dict(
            index=len(segments) + 1,
            a=str(a), b=str(b), t=str(t),
            L=str(L), Lc=str(Lc),
            best_design=list(info[0]), best_rule=list(info[1]),
            margin_lower=str(m), margin_lower_float=float(m),
            a_float=float(a), b_float=float(b), t_float=float(t),
        ))
        a = b
    out = {
        "note": ("R18 ε0=1/28 分段固定有理先验候选（build_cover.py 数值定位 t，"
                 "verify_cover.py 用 Fraction 重算全部严格证书）"),
        "eps0": str(EPS0),
        "h_start": str(H_START),
        "h_end": str(H_END),
        "hhi_upper_bound": str(HHI_UPPER),
        "hhi_upper_bound_float": float(HHI_UPPER),
        "rad_lo": str(RAD_LO),
        "rad_hi": str(RAD_HI),
        "c_proof": str(CPR),
        "c": str(C5),
        "grid": G,
        "n_segments": len(segments),
        "segments": segments,
    }
    out_path = os.path.join(HERE, "cover_segments.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, ensure_ascii=False)
    print(f"R18 build cover: segments={len(segments)} "
          f"range=[{H_START},{H_END}] for eps0={EPS0} "
          f"time={time.time()-t0:.2f}s")
    print(f"min margin={min(F(s['margin_lower']) for s in segments)} "
          f"({min(float(s['margin_lower_float']) for s in segments):.6e})")
    print("PASS")


if __name__ == "__main__":
    main()