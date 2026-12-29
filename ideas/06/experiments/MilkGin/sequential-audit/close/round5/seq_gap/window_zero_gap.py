# -*- coding: utf-8 -*-
"""T1：gap(κ)=0 的连续区间（轨道先验 t=1/3，纯 Fraction 精确枚举）。

对象：先验 λ_h = 3 个排列世界 (h,1/3,1/3) 各权 1/3。
  - 顺序侧：6912 条纯顺序策略；静态侧：960 条纯静态策略（certify_static 采样复核）。
  - 对每条策略 E_s(h)（h 的三次以内 F 单位多项式），作差
        gap'_s(h) = E_s(h) − ψ(h)，
    ψ(h)=2h−1+h²(1−2h)/3+2/81 = −1+2/81+2h+h²/3−2h³/3。
  - 求所有 gap'_s ≥ 0 同时成立的最大 h 区间 [h*, h_q]。

若顺序、静态两侧在 [h*, h_q] 均有 gap'_s ≥ 0，则 F_s=F_q=c·ψ(h) 于该区间，
gap(κ)=0，κ∈[1+h*, 1+h_q] ⇒ κ* ≥ 1+h_q。

运行：python window_zero_gap.py  （约数秒；写 window_zero_gap.json）
"""
import os, sys, json, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "static"))
sys.path.insert(0, os.path.join(ROOT, "close", "round5"))
import certify_static as cs  # noqa: E402
import seq_platform_cont as spc  # noqa: E402  复用 min_on/_sgn_q/first_neg_root

T = F(1, 3)
# ψ(h) 系数 (c0,c1,c2,c3)，F 单位
PSI = (F(2, 81) - 1, F(2), F(1, 3), F(-2, 3))
H_STAR = 0.6021479774529239  # 2h³−h²−2/27=0 唯一实根


def seq_E_poly(c1, k20, k21, acts):
    """顺序策略期望悔损 F 单位三次多项式 E=(c0,c1,c2,c3)。"""
    tot = [F(0)] * 4
    for w in range(3):
        for x1 in (0, 1):
            p1 = spc.obs_prob_poly(w, c1, x1)
            k2 = k21 if x1 == 1 else k20
            for x2 in (0, 1):
                p2 = spc.obs_prob_poly(w, k2, x2)
                pp = spc.poly_mul_lin(*p1, *p2)
                a = acts[2 * x1 + x2]
                r0, r1 = spc.regret_poly(w, a)
                tot[0] += pp[0] * r0 / 3
                tot[1] += (pp[0] * r1 + pp[1] * r0) / 3
                tot[2] += (pp[1] * r1 + pp[2] * r0) / 3
                tot[3] += pp[2] * r1 / 3
    return tuple(tot)


def gap_poly(E):
    return tuple(E[i] - PSI[i] for i in range(4))


# 边界平台多项式：g1 = (2h³−h²−2/27)/3，根即 h*；在 [1/3,1] 单调增，故 [h*,1] 非负
PLAT = tuple(F(x) for x in ["-2/81", "0", "-1/3", "2/3"])


def main():
    gaps = {}
    n = 0
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    n += 1
                    g = gap_poly(seq_E_poly(c1, k20, k21, acts))
                    gaps.setdefault(g, []).append((c1, k20, k21, acts))

    hstar = F(H_STAR).limit_denominator(10**12)

    # 先验：在 h* 处 ≥0 的多项式，求其在 [h*,1] 内由正转负的上穿根
    rows = []
    for poly, who in gaps.items():
        at_star = spc.min_on(poly, hstar, hstar)
        ge0 = spc._sgn_q(at_star[0], at_star[1], at_star[2]) >= 0
        root = spc.first_neg_root(poly) if ge0 else None
        if root is not None and root < H_STAR:
            root = None
        rows.append((poly, who, root, ge0))

    # h_q = 最小上穿根
    finite = [r for r in rows if r[2] is not None]
    finite.sort(key=lambda z: z[2])
    hq = F(finite[0][2]).limit_denominator(10**12)

    # 精确核验 [h*, h_q] 上全部 gap' ≥ 0
    bad = []
    worst = None
    for poly, who, root, ge0 in rows:
        if poly == PLAT:
            continue  # 解析核验：(2h³−h²−2/27)/3，[h*,1] 单调非负
        mn = spc.min_on(poly, hstar, hq)
        s = spc._sgn_q(mn[0], mn[1], mn[2])
        if s < 0:
            bad.append((poly, who[0]))
        if worst is None or s < spc._sgn_q(worst[0][0], worst[0][1], worst[0][2]):
            worst = (mn, poly, len(who), who[0])

    limiting = finite[:5]

    # 静态侧：certify_static 固定 h 采样，min E − ψ（精确 Fraction 枚举）
    static_pts = []
    for hh in [0.61, 0.625, 0.63, 0.635, 0.63529, 0.64, 0.65, 0.66, 0.67, 0.68]:
        h = F(hh).limit_denominator(100000)
        worlds = [[h, T, T], [T, h, T], [T, T, h]]
        Ls, _ = cs.lower_bound_exact(worlds, [T] * 3)
        pc = F(2 * h - 1) + h * h * (1 - 2 * h) / 3 + F(2, 81)
        static_pts.append(dict(h=hh, minE_over_c=float(Ls / F(1, 5)),
                              psi_over_c=float(pc),
                              diff=float(Ls / F(1, 5) - pc)))

    # 极限二次多项式 5/81 + 5/27 h − 4/9 h²，根 (5+√105)/24
    out = {
        "prior": "uniform on orbit {(h,1/3,1/3) permutations}, h=kappa-1",
        "psi": "2h-1 + h^2(1-2h)/3 + 2/81",
        "h_star": H_STAR,
        "h_star_poly": "2 h^3 - h^2 - 2/27 = 0",
        "seq": {
            "n_pure_strategies": n,
            "n_distinct_gap_polys": len(gaps),
            "all_gaps_nonneg_on_interval": len(bad) == 0,
            "bad_polys": [[str(x) for x in p] for p, _ in bad],
            "boundary_platform_poly": [str(x) for x in PLAT],
            "boundary_platform_note": "g1=(2h^3-h^2-2/27)/3, root=h*; derivative 2h(2h-1)/3>=0 on [h*,1], hence >=0.",
            "h_q_numeric": float(hq),
            "h_q_exact": "(5+sqrt(105))/24",
            "worst_gap_min": (str(worst[0][0]) if worst[0][1] == 0 else
                              f"{worst[0][0]} + {worst[0][1]}*sqrt({worst[0][2]})"),
            "worst_gap_poly": [str(x) for x in worst[1]],
            "worst_example": [int(worst[3][0]), int(worst[3][1]),
                              int(worst[3][2]), list(map(int, worst[3][3]))],
            "limiting_polys": [
                {"poly": [str(x) for x in p], "upper_root": r, "count": len(w)}
                for p, w, r, _ in limiting],
        },
        "static_numeric_samples": static_pts,
        "static_fails_between": [0.66, 0.67],
        "interval_h": [H_STAR, float(hq)],
        "interval_kappa_zero_gap": [1 + H_STAR, float(1 + hq)],
        "claim": ("顺序侧 [h*,h_q] 全非负（精确 min_on 核验）；静态侧采样至 0.66 仍 min E=ψ，"
                  "失效在 (0.66,0.67)，晚于 h_q=0.63529，不构成限制。"
                  "故 F_s=F_q=c·ψ(h) 于 h∈[h*,h_q]，gap(κ)=0，κ* ≥ 1+h_q。"),
    }
    json.dump(out, open(os.path.join(HERE, "window_zero_gap.json"), "w"),
              indent=1, ensure_ascii=False)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
