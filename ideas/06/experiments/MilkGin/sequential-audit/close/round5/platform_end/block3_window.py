# -*- coding: utf-8 -*-
"""Block (3)：静态 ψ 窗口 h∈[h*,5/8]，F_s(κ)=ψ(h)。

上界：ψ 策略本身（同类对均匀，11→J_i，其余→MAJ）的 sup 悔损 = ψ(h)，见 block2。
下界：轨道先验 λ_h 上枚举 960 条纯静态策略，gap'_s(h)=E_s(h)−ψ(h) ≥ 0。
E_s(h) 三次以内 Fraction 多项式；区间最小值用 Q(√D) 精确比较。
认证区间取有理端点 [H_STAR_LO, 5/8]（H_STAR_LO=0.6021 < h*=0.6021479…），
窄条 [h*, H_STAR_LO] 由端点值 + Sturm 无根计数复核。
"""
import os, sys, itertools, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import platform_common as pc  # noqa: E402
from block1_orbit import static_strategy_E, DESIGNS  # noqa: E402

# ψ(h) = 2h−1 + h²(1−2h)/3 + 2/81
PSI_POLY = (F(-79, 81), F(2), F(1, 3), F(-2, 3))


def enumerate_gaps():
    """返回 {gap'_poly: [(design,rule),...]}。"""
    gaps = {}
    n = 0
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        for rule in itertools.product(range(4), repeat=n_out):
            E = static_strategy_E(d, rule)
            E4 = list(E) + [F(0)] * (4 - len(E))
            gap = pc.poly_trim(tuple(E4[i] - PSI_POLY[i] for i in range(4)))
            gaps.setdefault(gap, []).append((d, rule))
            n += 1
    return gaps, n


NEG_G_PSI = tuple(-x for x in pc.G_PSI)


def main():
    gaps, n = enumerate_gaps()
    lo, hi = pc.H_STAR_LO, pc.FIVE_EIGHTH
    rows = []
    failures = []
    zero = []
    exceptions = []
    for poly, who in gaps.items():
        mn = pc.min_on_exact(poly, lo, hi)
        sgn = pc.spc._sgn_q(mn[0], mn[1], mn[2])
        v_lo = pc.poly_eval(poly, lo)
        v_hi = pc.poly_eval(poly, hi)
        n_win = pc.sturm_count(poly, lo, hi)
        rec = {"poly": list(map(str, poly)), "min_sign": sgn,
               "min": (str(mn[0]) if mn[1] == 0 else f"{mn[0]}+{mn[1]}√{mn[2]}"),
               "min_float": float(mn[0]) + float(mn[1]) * (float(mn[2]) ** 0.5),
               "g(lo)": str(v_lo), "g(hi)": str(v_hi), "roots_in_window": n_win,
               "n_examples": len(who), "example": [list(map(str, x)) for x in who[0]]}
        rows.append(rec)
        if all(x == 0 for x in poly):
            zero.append(rec)
            continue
        # 例外：±gψ，仅在 h* 处取 0；h≥h* 时 −gψ ≥0（gψ 单调降）
        if pc.poly_trim(poly) == NEG_G_PSI:
            v_midhi = pc.poly_eval(poly, pc.H_STAR_HI)
            n_tail = pc.sturm_count(poly, pc.H_STAR_HI, hi)
            rec["note"] = "−gψ：h≥h* 时 ≥0（gψ 单调降、h* 处为 0）"
            rec["g(h*_hi)"] = str(v_midhi)
            rec["roots_in_(h*_hi,5/8)"] = n_tail
            exceptions.append(rec)
            continue
        if sgn < 0 or v_lo < 0 or v_hi < 0 or n_win > 0:
            failures.append(rec)

    rows.sort(key=lambda z: z["min_float"])
    normal = [r for r in rows if r not in exceptions and r not in zero]
    report = {
        "window_h": "[h*, 5/8]", "window_kappa": "[1+h*, 13/8]",
        "certified_interval_h": f"[{lo}, {hi}] (H_STAR_LO=0.6021 < h*={pc.H_STAR_DEC})",
        "psi_poly": list(map(str, PSI_POLY)),
        "n_pure_strategies": n, "n_distinct_polys": len(gaps),
        "all_gap_nonneg": len(failures) == 0,
        "zero_gap_strategies": zero,
        "exceptions_gpsi": exceptions,
        "worst_gap_normal": normal[0] if normal else None,
        "failures": failures,
        "note": "gap'_s=E_s−ψ；非负 ⟹ min_s E_s/c ≥ ψ(h)；ψ 类策略恒等 0 ⟹ min=ψ(h)。",
    }
    out = os.path.join(HERE, "block3_window.json")
    json.dump(report, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps({k: v for k, v in report.items() if k != "zero_gap_strategies"},
                     indent=1, ensure_ascii=False))
    print("zero-gap strategies:", json.dumps(zero, ensure_ascii=False))
    return report


if __name__ == "__main__":
    main()
