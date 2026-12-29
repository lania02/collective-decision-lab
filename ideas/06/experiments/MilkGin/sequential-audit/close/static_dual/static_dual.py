# -*- coding: utf-8 -*-
"""
static_dual.py — 静态两次审计 LP 对偶证书（方向 06，κ=2 基准 + κ 平台扫描）。

口径（MODEL.md / CLOSED_FORM_STATIC.md）：
  c=1/5，动作 {MAJ,J1,J2,J3}；acc_MAJ=1−c(r1+r2+r3)，acc_i=1−c+c(r_i−r_j−r_l)。
  可行域 D(κ)={ r∈[0,1]^3 : 1−r_i+r_j+r_l ≤ κ, ∀i }；κ=2 即标准 floor 3/5。
  悔损 R(r,a)=max_b acc_b(r)−acc_a(r)。

下界：固定先验 λ 下，期望悔损对设计分布/动作分布线性，最小值在顶点取得；
枚举 6 个类对 × 全部确定性规则即得精确 Bayesian 下界 Ls（certify_static）。
本脚本只写本目录；复用 static/seq 既有核验模块，不修改其文件。

输出：dual_cert.json（κ=2 对偶族/最优响应/上界策略；κ 扫描轨道族与值；定理间隙核验）。
"""
import os, sys, json, itertools
from fractions import Fraction as F

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(ROOT, "static"))
sys.path.insert(0, os.path.join(ROOT, "seq"))

import certify_static as cs          # noqa: E402
import certify_seq as cseq          # noqa: E402
import sympy as sp                   # noqa: E402

C = F(1, 5)
HERE = os.path.dirname(os.path.abspath(__file__))


# ---------------------------------------------------------------------------
# 工具
# ---------------------------------------------------------------------------
def orbit(h, t):
    return [[h, t, t], [t, h, t], [t, t, h]]


def feasible(r, kappa):
    if not all(F(0) <= x <= 1 for x in r):
        return False
    for i in range(3):
        j, l = [x for x in range(3) if x != i]
        if 1 - r[i] + r[j] + r[l] > kappa + F(1, 10**9):
            return False
    return True


def frac(x):
    return x if isinstance(x, F) else F(str(x))


# ---------------------------------------------------------------------------
# Block A：κ=2 基准点（标准 floor）对偶证书
# ---------------------------------------------------------------------------
def block_kappa2():
    cert = json.load(open(os.path.join(ROOT, "static", "cert_static.json"), encoding="utf-8"))
    low = cert["lower"]
    worlds = [[frac(x) for x in w] for w in low["worlds"]]
    weights = [frac(x) for x in low["weights"]]
    Ls, info = cs.lower_bound_exact(worlds, weights)
    claimed = frac(low["value"])
    assert Ls == claimed, f"lower mismatch {Ls} != {claimed}"

    up = cert["upper"]
    res = {
        "kappa": "2",
        "note": "连续对偶最优坐标为代数无理数；本块为有限有理世界 LP 对偶证书（下界 L），"
                "上界策略 sup 见 upper；连续值 V_static=0.095743239060423（闭式，见 minpoly/）。",
        "dual_worlds": [[str(x) for x in w] for w in worlds],
        "dual_weights": [str(w) for w in weights],
        "dual_value_L_acc": str(Ls),
        "dual_value_L_float": float(Ls),
        "optimal_response_design": list(info[0]),
        "optimal_response_rule": list(info[1]),
        "primal_upper": {
            "design_mu": up["design_mu"],
            "rules": up["rules"],
            "q_00": up["q_00"],
            "u_11": up.get("u_11", "1/2"),
            "U_acc": up["value"],
            "U_float": float(frac(up["value"])),
            "U_tight_bernstein": up["achieved_ub"],
            "U_tight_float": float(frac(up["achieved_ub"])),
        },
        "closed_form_dual": {
            "family": "3 个排列世界 (p,1,p) 各权 (1−t)/3 + 1 个 (q,q,q) 权 t",
            "u_star": "0.6065168391541685",
            "q_star": "0.0170569014670679",
            "p_star_eq_1-u": "0.3934831608458315",
            "V_star": "0.0957432390604231",
            "minpoly_V_ref": "../minpoly/minpoly_V.txt (deg 9)",
        },
    }
    return res


# ---------------------------------------------------------------------------
# Block B：κ 扫描（轨道族 (h,t,t)，h=κ−1）
# ---------------------------------------------------------------------------
SWEEP_KS = [("3/2", "1.50"), ("31/20", "1.55"), ("8/5", "1.60"),
            ("165/100", "1.65"), ("17/10", "1.70")]
T_GRID = [F(1, 4), F(1, 3), F(3, 8), F(2, 5), F(1, 2)]


def block_sweep():
    out = []
    for ks, kf in SWEEP_KS:
        k = frac(ks)
        h = k - 1
        best = None
        for t in T_GRID:
            W = orbit(h, t)
            if not all(feasible(r, k) for r in W):
                continue
            w = [F(1, 3)] * 3
            Ls, info = cs.lower_bound_exact(W, w)
            Lq, _, _ = cseq.backward_induction(W, w)
            cand = (Ls, Lq, t, W, info)
            if best is None or Ls > best[0]:
                best = cand
        Ls, Lq, t, W, info = best
        plat = 2 * k - 3  # F=V/c 平台
        out.append({
            "kappa": ks, "kappa_float": kf, "h": str(h), "t": str(t),
            "worlds": [[str(x) for x in r] for r in W],
            "weights": ["1/3"] * 3,
            "Ls_acc": str(Ls), "Ls_over_c": str(Ls / C), "Ls_over_c_float": float(Ls / C),
            "Lq_acc": str(Lq), "Lq_over_c_float": float(Lq / C),
            "platform_F_2k-3": str(plat), "platform_float": float(plat),
            "on_platform": bool(Ls / C == plat),
            "optimal_design": list(info[0]), "optimal_rule": list(info[1]),
        })
    return out


# ---------------------------------------------------------------------------
# Block C：解析平台下界定理核验（t=1/3，h∈[1/2,3/5]）
# 对全部设计 × 确定性规则，重建期望悔损 E(h) 多项式；
# gap=E(h)−c(2h−1) 在区间端点与实临界点处求值，核验非负。
# ---------------------------------------------------------------------------
def block_theorem():
    h = sp.Symbol("h")
    t = sp.Rational(1, 3)
    Csp = sp.Rational(1, 5)
    d = 2 * h - 2 * t
    # 悔损向量（序 [MAJ,J0,J1,J2]）；世界 1/2/3 最优分别为 J0/J1/J2（h≥1/2 成立）
    regs = [
        [Csp * (2 * h - 1), sp.Integer(0), Csp * d, Csp * d],
        [Csp * (2 * h - 1), Csp * d, sp.Integer(0), Csp * d],
        [Csp * (2 * h - 1), Csp * d, Csp * d, sp.Integer(0)],
    ]
    designs = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]

    def probs(r, dd):
        k, l = dd
        if k == l:
            ri = r[k]
            return [(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2]
        ri, rj = r[k], r[l]
        return [(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj]

    worlds = orbit(h, t)
    lo, hi = sp.Rational(1, 2), sp.Rational(3, 5)
    gaps = {}
    for dd in designs:
        Ps = [probs(r, dd) for r in worlds]
        n_out = len(Ps[0])
        for rule in itertools.product(range(4), repeat=n_out):
            E = sp.Integer(0)
            for w in range(3):
                for o in range(n_out):
                    E += sp.Rational(1, 3) * Ps[w][o] * regs[w][rule[o]]
            gap = sp.simplify(E - Csp * (2 * h - 1))
            gaps.setdefault(sp.expand(gap), []).append((dd, rule))

    rows = []
    for gap, who in gaps.items():
        crit = sp.solve(sp.diff(gap, h), h)
        pts = [lo, hi] + [x for x in crit if x.is_real and lo <= x <= hi]
        mn = sp.simplify(min(gap.subs(h, x) for x in pts))
        rows.append((mn, gap, len(who)))
    rows.sort(key=lambda z: sp.N(z[0]))
    all_nonneg = all(sp.N(mn) >= -1e-12 for mn, _, _ in rows)
    return {
        "interval_kappa": "[3/2, 8/5]",
        "interval_h": "[1/2, 3/5]",
        "prior": "uniform orbit (h,1/3,1/3) permutations, weight 1/3",
        "n_rules_checked": sum(n for _, _, n in rows),
        "distinct_gap_polys": len(rows),
        "min_nonzero_gap": str(rows[1][0]),
        "min_nonzero_gap_float": float(sp.N(rows[1][0])),
        "all_gaps_nonneg": bool(all_nonneg),
        "equality_rules": [str(w) for _, w in gaps[sp.Integer(0)]],
        "claim": "V_static(κ)=c(2κ−3) for κ∈[3/2,8/5]；下界由本先验收敛，上界由恒选 MAJ 策略 (P2) 给出。",
    }


def main():
    out = {
        "model": "static two-audit minimax, c=1/5, floor 3/5, actions MAJ/J1/J2/J3",
        "block_kappa2": block_kappa2(),
        "sweep": block_sweep(),
        "theorem": block_theorem(),
    }
    json.dump(out, open(os.path.join(HERE, "dual_cert.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)

    b2 = out["block_kappa2"]
    print(f"[κ=2] L={b2['dual_value_L_float']:.10f}  U={b2['primal_upper']['U_float']:.10f}  "
          f"tight U={b2['primal_upper']['U_tight_float']:.10f}")
    print(f"[κ=2] response design={b2['optimal_response_design']} rule={b2['optimal_response_rule']}")
    for r in out["sweep"]:
        print(f"[κ={r['kappa_float']}] t={r['t']} Ls/c={r['Ls_over_c_float']:.5f} "
              f"plat={r['platform_float']:.5f} on_platform={r['on_platform']} "
              f"design={r['optimal_design']} rule={r['optimal_rule']}")
    th = out["theorem"]
    print(f"[theorem] gaps nonneg={th['all_gaps_nonneg']} min nonzero={th['min_nonzero_gap']} "
          f"({th['min_nonzero_gap_float']:.2e}), rules={th['n_rules_checked']}")
    print("dual_cert.json written.")


if __name__ == "__main__":
    main()
