# -*- coding: utf-8 -*-
"""顺序侧平台连续区间定理（orbit 先验 t=1/3，纯 Fraction 精确枚举 + 三次多项式非负判定）

结论对象：V_seq(κ)=V_static(κ)=c(2κ−3) 对 κ∈[3/2, 8/5]（h=κ−1∈[1/2, 3/5]）。
方法：
  先验 λ_h = 3 个排列世界 (h,t,t)（t=1/3）上均匀权 1/3（均在 D(κ) 内：d_max=1+h=κ）。
  F_q(κ) ≥ L_q(κ) = min_{顺序策略 s} E_{λ_h}[s]  （minimax 下界）。
  顺序纯策略 = (c1, k2(0), k2(1), a(0,0), a(0,1), a(1,0), a(1,1))：3·3·3·4⁴ = 6912 条。
  对每条策略，E_s(h) 是 h 的三次以内多项式（Fraction 精确系数）；
  gap_s(h) = E_s(h) − (2h−1)，逐条做精确非负判定（端点 + 导数根，Q(√D) 精确比较）。
  全部 gap_s ≥ 0 且存在 gap≡0 的策略 ⇒ L_q(κ)=2κ−3=min E 上界(P2) ⇒ F_q=2κ−3。
另给：轨道先验失效点 h*（第一条 gap_s 在 [1/2,1] 上取负的临界点），说明该先验不能越过它。

运行：python seq_platform_cont.py     （纯标准库，约 1–2 s；写 seq_platform_cont.json）
"""
import os, json, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
T = F(1, 3)
LO, HI = F(1, 2), F(3, 5)


def poly_mul_lin(a0, a1, b0, b1):
    """(a0+a1 h)(b0+b1 h) -> (c0,c1,c2)"""
    return (a0 * b0, a0 * b1 + a1 * b0, a1 * b1)


def regret_poly(w, a):
    """F 单位悔损多项式 (c0,c1) 关于 h，世界 w 为排列 (h,t,t) 中特殊坐标=w。"""
    if a == 0:       # MAJ
        return (F(-1), F(2))
    if a == 1 + w:   # J_w
        return (F(0), F(0))
    return (F(-2, 3), F(2))


def obs_prob_poly(w, cls, x):
    """P(观测 x | 类 cls, 世界 w) 作为 h 的线性多项式 (c0,c1)。"""
    if cls == w:
        return (F(0), F(1)) if x == 1 else (F(1), F(-1))
    p = T if x == 1 else 1 - T
    return (p, F(0))


def strategy_gap_poly(c1, k20, k21, acts):
    """acts = (a00,a01,a10,a11) 对应 (x1,x2)=(0,0),(0,1),(1,0),(1,1)。"""
    tot = [F(0), F(0), F(0), F(0)]
    for w in range(3):
        for x1 in (0, 1):
            p1 = obs_prob_poly(w, c1, x1)
            k2 = k21 if x1 == 1 else k20
            for x2 in (0, 1):
                p2 = obs_prob_poly(w, k2, x2)
                pp = poly_mul_lin(p1[0], p1[1], p2[0], p2[1])  # (c0,c1,c2)
                a = acts[2 * x1 + x2]
                r0, r1 = regret_poly(w, a)
                c0 = pp[0] * r0
                c1_ = pp[0] * r1 + pp[1] * r0
                c2 = pp[1] * r1 + pp[2] * r0
                c3 = pp[2] * r1
                tot[0] += c0 / 3
                tot[1] += c1_ / 3
                tot[2] += c2 / 3
                tot[3] += c3 / 3
    # gap = E − (2h−1)
    return (tot[0] + 1, tot[1] - 2, tot[2], tot[3])


def _sgn_q(A, B, D):
    """sign of A + B*sqrt(D) exactly (A,B,D Fractions, D>=0)."""
    if B == 0 or D == 0:
        return (A > 0) - (A < 0)
    if A == 0:
        return (B > 0) - (B < 0)
    if (A > 0) == (B > 0):
        return 1 if A > 0 else -1
    diff = A * A - B * B * D
    if diff == 0:
        return 0
    if A > 0:
        return 1 if diff > 0 else -1
    return -1 if diff > 0 else 1


def min_on(poly, lo, hi):
    """三次以内多项式在 [lo,hi] 上的精确最小值：返回 (A, B, D) 表示 A+B*sqrt(D)。"""
    poly = list(poly)
    while len(poly) > 1 and poly[-1] == 0:
        poly.pop()
    c = poly + [F(0)] * (4 - len(poly))
    c0, c1, c2, c3 = c
    crit = []
    if c3 != 0:
        D = c2 * c2 - 3 * c3 * c1
        if D >= 0:
            for sg in (1, -1):
                crit.append((-c2 / (3 * c3), F(sg) / (3 * c3), D))
    elif c2 != 0:
        crit.append((-c1 / (2 * c2), F(0), F(0)))
    cands = [(lo, F(0), F(0)), (hi, F(0), F(0))]
    for (u, v, D) in crit:
        if _sgn_q(u - lo, v, D) >= 0 and _sgn_q(hi - u, -v, D) >= 0:
            cands.append((u, v, D))
    best = None
    for (u, v, D) in cands:
        if v == 0:
            A = F(0)
            for coef in reversed(c):
                A = A * u + coef
            B = F(0)
        else:
            A, B = F(0), F(0)
            cur = (F(1), F(0))
            for coef in c:
                A += coef * cur[0]
                B += coef * cur[1]
                cur = (cur[0] * u + cur[1] * v * D, cur[0] * v + cur[1] * u)
        if best is None or _sgn_q(A - best[0], B - best[1], D) < 0:
            best = (A, B, D)
    return best


def first_neg_root(poly):
    """返回 poly 在 h≥1/2 之后首次变负的临界点（float，网格+二分足够报告用），无则 None。"""
    c0, c1, c2, c3 = poly

    def val(h):
        return float(c0) + float(c1) * h + float(c2) * h * h + float(c3) * h * h * h
    if val(0.5) < 0:
        return 0.5
    N = 4000
    prev_h = 0.5
    for i in range(1, N + 1):
        h = 0.5 + 0.5 * i / N
        if val(h) < 0:
            a, b = prev_h, h
            for _ in range(100):
                m = (a + b) / 2
                if val(m) < 0:
                    b = m
                else:
                    a = m
            return (a + b) / 2
        prev_h = h
    return None


def main():
    gaps = {}
    n = 0
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    n += 1
                    g = strategy_gap_poly(c1, k20, k21, acts)
                    gaps.setdefault(g, []).append((c1, k20, k21, acts))
    rows = []
    for poly, who in gaps.items():
        mn = min_on(poly, LO, HI)
        rows.append((mn, poly, len(who), who[0]))
    rows.sort(key=lambda z: _sgn_q(z[0][0], z[0][1], z[0][2]))
    all_nonneg = all(_sgn_q(mn[0], mn[1], mn[2]) >= 0 for mn, _, _, _ in rows)
    min_pos = None
    for mn, poly, cnt, who in rows:
        if _sgn_q(mn[0], mn[1], mn[2]) > 0:
            min_pos = (mn, poly, cnt)
            break
    zero_strats = sum(len(who) for poly, who in gaps.items() if all(x == 0 for x in poly))
    fail = None
    for poly in gaps:
        r = first_neg_root(poly)
        if r is not None and (fail is None or r < fail[0]):
            fail = (r, poly)
    out = {
        "prior": "uniform on orbit {(h,1/3,1/3) permutations}, h = kappa-1",
        "interval_h": "[1/2, 3/5]", "interval_kappa": "[3/2, 8/5]",
        "n_pure_strategies_enumerated": n,
        "n_distinct_gap_polys": len(gaps),
        "all_gaps_nonneg_on_interval": bool(all_nonneg),
        "min_gap_on_interval": str(rows[0][0][0]) if rows[0][0][1] == 0 else
                               f"{rows[0][0][0]} + {rows[0][0][1]}*sqrt({rows[0][0][2]})",
        "min_gap_float": float(rows[0][0][0]) + float(rows[0][0][1]) * (float(rows[0][0][2]) ** 0.5),
        "worst_gap_poly": [str(x) for x in rows[0][1]],
        "worst_poly_count": rows[0][2],
        "worst_example_strategy": [int(rows[0][3][0]), int(rows[0][3][1]), int(rows[0][3][2]),
                                   list(map(int, rows[0][3][3]))],
        "min_positive_gap": (str(min_pos[0][0]) if min_pos[0][1] == 0 else
                             f"{min_pos[0][0]} + {min_pos[0][1]}*sqrt({min_pos[0][2]})") if min_pos else None,
        "min_positive_gap_float": (float(min_pos[0][0]) + float(min_pos[0][1]) * float(min_pos[0][2]) ** 0.5) if min_pos else None,
        "n_zero_gap_strategies": zero_strats,
        "orbit_prior_first_failure_h": fail[0] if fail else None,
        "orbit_prior_first_failure_kappa": (1 + fail[0]) if fail else None,
        "orbit_prior_first_failure_poly": [str(x) for x in fail[1]] if fail else None,
        "claim": "V_seq(kappa)=V_static(kappa)=c(2*kappa-3) for kappa in [3/2, 8/5] "
                 "(lower via orbit prior t=1/3 over all 6912 pure sequential strategies; upper P2).",
    }
    json.dump(out, open(os.path.join(HERE, "seq_platform_cont.json"), "w"), indent=1)
    print(json.dumps(out, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()