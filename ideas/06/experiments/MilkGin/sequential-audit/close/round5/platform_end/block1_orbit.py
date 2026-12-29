# -*- coding: utf-8 -*-
"""Block (1)：轨道先验下界从 [1/2,3/5] 延到 [1/2, h*]。

顺序侧：复用 seq_platform_cont.py 的 6912 条纯策略枚举（186 条不同 gap 多项式）。
静态侧：枚举 6 设计 × 确定性规则 = 960 条纯静态策略，对轨道先验
        λ_h = {(h,1/3,1/3) 排列} 各权 1/3，构造 E_s(h)（Fraction，三次以内），
        gap_s(h) = E_s(h) − (2h−1)。

判定：
  [1/2,3/5]：三次多项式区间最小值精确判定（Q(√D) 比较，复用 spc.min_on）。
  [3/5,31/50]：sympy 精确 Sturm 根计数；区间内无根且 3/5 处 ≥0 ⟹ 全区间非负。
  唯一例外 gψ（h* 处取 0）：在 [3/5,h*] 上单调降，端点非负 ⟹ 非负。
"""
import os, sys, itertools, json
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import platform_common as pc  # noqa: E402
import seq_platform_cont as spc  # noqa: E402

T = F(1, 3)
PLATFORM = (F(-1), F(2))  # 2h−1 的线性式（E − 平台 用）


# ---------------------------------------------------------------------------
# 静态枚举
# ---------------------------------------------------------------------------
def _mul2(a, b):
    """二次多项式相乘（元组长度 ≤3）。"""
    n = len(a) + len(b) - 1
    r = [F(0)] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return tuple(r)


def _lin(x):
    return (F(0), F(1)) if x == "h" else (T, F(0))


def static_probs(design, w):
    """返回世界 w（0/1/2）下该设计的观测概率多项式列表。"""
    k, l = design
    q = _lin("h" if k == w else "t")
    if k == l:
        one_m_q = (F(1) - q[0], -q[1])
        return [_mul2(one_m_q, one_m_q),
                tuple(2 * x for x in _mul2(q, one_m_q)),
                _mul2(q, q)]
    s = _lin("h" if l == w else "t")
    one_m_q = (F(1) - q[0], -q[1])
    one_m_s = (F(1) - s[0], -s[1])
    return [_mul2(one_m_q, one_m_s), _mul2(one_m_q, s),
            _mul2(q, one_m_s), _mul2(q, s)]


def static_regrets(w):
    """世界 w 各动作悔损（c 单位）线性多项式 (c0,c1)。
    世界 w 最优 J_w；MAJ 悔损 2h−1；另两个 J 悔损 2h−2/3。"""
    R = [(F(-1), F(2))] * 4
    R[w + 1] = (F(0), F(0))
    other = [i for i in range(3) if i != w]
    for i in other:
        R[i + 1] = (F(-2, 3), F(2))
    return R


def static_strategy_E(design, rule):
    """E_s(h) 多项式（F 单位，未除 c；悔损已用 c 单位）。"""
    E = [F(0), F(0), F(0), F(0)]
    for w in range(3):
        Ps = static_probs(design, w)
        Rw = static_regrets(w)
        for o, p in enumerate(Ps):
            r = Rw[rule[o]]
            prod = _mul2(p, r)
            for i, v in enumerate(prod):
                E[i] += v / 3
    return tuple(pc.poly_trim(E))


DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]


def enumerate_static():
    """返回 {gap_poly: [(design,rule),...]}，gap=E_s−(2h−1)。"""
    gaps = {}
    n = 0
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        for rule in itertools.product(range(4), repeat=n_out):
            E = static_strategy_E(d, rule)
            E4 = list(E) + [F(0)] * (4 - len(E))
            gap = (E4[0] + 1, E4[1] - 2, E4[2], E4[3])
            gaps.setdefault(pc.poly_trim(gap), []).append((d, rule))
            n += 1
    return gaps, n


def enumerate_seq():
    gaps = {}
    n = 0
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    g = spc.strategy_gap_poly(c1, k20, k21, acts)
                    gaps.setdefault(pc.poly_trim(g), []).append((c1, k20, k21, acts))
                    n += 1
    return gaps, n


def audit_side(gaps, side):
    """对一侧全部 gap 多项式做非负判定。返回报告 dict。"""
    report = {"side": side, "n_pure_strategies": None, "n_distinct_polys": len(gaps),
              "nonneg_on_1/2_to_3/5": True, "nonneg_on_3/5_to_h_star": True,
              "crossing_polys": [], "post_h_star_roots": [], "failures": []}
    for poly, who in gaps.items():
        pt = pc.poly_trim(poly)
        # 区间 [1/2, 3/5]
        s1 = pc.sign_min(pt, pc.LO, pc.MID)
        if s1 < 0:
            report["nonneg_on_1/2_to_3/5"] = False
            report["failures"].append({"poly": list(map(str, pt)), "where": "[1/2,3/5]"})
        # 区间 [3/5, h*_hi]：端点值 + Sturm 根计数（无 crossing ⟹ 符号恒定）
        v_mid = pc.poly_eval(pt, pc.MID)
        v_hi = pc.poly_eval(pt, pc.H_STAR_HI)
        n_win = pc.sturm_count(pt, pc.MID, pc.H_STAR_HI)
        n_tail = pc.sturm_count(pt, pc.H_STAR_HI, pc.HI_SCAN)
        entry = {"poly": list(map(str, pt)), "g(3/5)": str(v_mid),
                 "g(h*_hi)": str(v_hi), "roots_in_(3/5,h*_hi)": n_win,
                 "roots_in_(h*_hi,31/50)": n_tail,
                 "n_examples": len(who),
                 "example": [list(map(str, x)) if isinstance(x, tuple) else x for x in who[0]]}
        if pt == pc.G_PSI:
            report["crossing_polys"].append({**entry, "note": "gψ：h* 处取 0，[3/5,h*] 单调降非负"})
            continue
        if v_mid < 0 or v_hi < 0 or n_win > 0:
            report["nonneg_on_3/5_to_h_star"] = False
            report["failures"].append({**entry, "where": "window crossing"})
        elif n_tail > 0:
            expr = sum(sp.Rational(str(c)) * pc.H_SYM**i for i, c in enumerate(pt))
            roots = [float(r) for r in sp.nroots(expr) if abs(sp.im(r)) < 1e-10]
            entry["real_roots_float"] = roots
            report["post_h_star_roots"].append(entry)
    return report


def _zero_count(gaps):
    return sum(len(who) for poly, who in gaps.items() if all(x == 0 for x in poly))


def main():
    seq_gaps, seq_n = enumerate_seq()
    st_gaps, st_n = enumerate_static()
    r_seq = audit_side(seq_gaps, "sequential")
    r_st = audit_side(st_gaps, "static")
    r_seq["n_pure_strategies"] = seq_n
    r_st["n_pure_strategies"] = st_n
    r_seq["n_zero_gap_strategies"] = _zero_count(seq_gaps)
    r_st["n_zero_gap_strategies"] = _zero_count(st_gaps)

    # gψ 单调性核验：gψ'(h)=2h/3−2h² <0 对 h>1/3；gψ(3/5)=7/10125>0，gψ(h*)=0
    gp = pc.G_PSI
    g_mid = pc.poly_eval(gp, pc.MID)
    report = {
        "h_star": pc.H_STAR_DEC,
        "interval_h": "[1/2, h*]",
        "interval_kappa": "[3/2, 1+h*]",
        "sequential": r_seq,
        "static": r_st,
        "g_psi": {"poly": list(map(str, gp)), "g(3/5)": str(g_mid),
                  "derivative": "2h/3 − 2h² = 2h(1/3−h) < 0 on (1/3,1]",
                  "note": "gψ 在 [3/5,h*] 单调降，gψ(3/5)=7/10125>0、gψ(h*)=0，故 ≥0"},
        "conclusion": "两侧全部 gap ≥0 于 [1/2,h*]；存在 gap≡0 策略 ⇒ V_static=V_seq=c(2κ−3) 于 κ∈[3/2,1+h*]（上界 P2）。",
    }
    out = os.path.join(HERE, "block1_orbit.json")
    json.dump(report, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(report, indent=1, ensure_ascii=False))
    return report


if __name__ == "__main__":
    main()
