# -*- coding: utf-8 -*-
"""先验 λ_h 上的静态纯策略下界证书（精确 Fraction）。

对象：960 条纯静态策略，gap'_s(h)=E_s(h)−ψ(h)。
结论（先验侧，注意不是域 sup）：
  * 全部 83 条不同 gap' 多项式在 [h*, 2/3] 上 ≥0（有理区间 [H_STAR_LO, 2/3]
    精确最小值判定；窄条 [h*, H_STAR_LO] 由 R5 block1 复核）。
  * 首条转负出现在 h=2/3（有理根），见证策略两条，其 gap' 多项式在 2/3 取 0、
    h>2/3 转负。
判定方法：三次多项式区间最小值 Q(√D) 精确比较（pc.min_on_exact / spc._sgn_q）；
交叉根用 sympy 符号解 + Sturm 根计数隔离。
"""
import os, sys, json
from fractions import Fraction as F
import sympy as sp

import common as C  # noqa: E402
import platform_common as pc  # noqa: E402

H = pc.H_SYM
TWO_THIRDS = F(2, 3)


def _expr(g):
    return sum(sp.Rational(str(c)) * H**i for i, c in enumerate(g))


NEG_G_PSI = tuple(-x for x in pc.G_PSI)


def certify_window(lo, hi):
    """全部 gap' 多项式在 [lo,hi] 上非负判定。返回报告。

    端点根允许（见证策略在 hi=2/3 取 0）；−gψ 为 R5 例外（h≥h* 时 ≥0）。
    """
    strat = C.enumerate_static()
    groups = {}
    for s in strat:
        groups.setdefault(C.gap_poly(s), []).append(s)
    rows, failures, zero, exceptions = [], [], [], []
    for g, who in groups.items():
        if all(x == 0 for x in g):
            zero.append(who)
            continue
        if pc.poly_trim(g) == NEG_G_PSI:
            exceptions.append({"poly": list(map(str, g)),
                               "note": "−gψ：h≥h* 时 ≥0（gψ 单调降、h* 处为 0），R5 例外"})
            continue
        mn = pc.min_on_exact(g, lo, hi)
        sgn = pc.spc._sgn_q(mn[0], mn[1], mn[2])
        v_lo = pc.poly_eval(g, lo)
        v_hi = pc.poly_eval(g, hi)
        n_win = pc.sturm_count(g, lo, hi)
        rec = {
            "poly": list(map(str, g)),
            "min_sign": sgn,
            "min": (str(mn[0]) if mn[1] == 0 else f"{mn[0]}+{mn[1]}√{mn[2]}"),
            "g(lo)": str(v_lo), "g(hi)": str(v_hi),
            "roots_in_open_window": n_win, "n_examples": len(who),
            "example": [list(map(str, who[0]["design"])), list(who[0]["rule"])],
        }
        rows.append(rec)
        if sgn < 0 or v_lo < 0 or v_hi < 0:
            failures.append(rec)
    return {
        "lo": str(lo), "hi": str(hi),
        "n_pure_strategies": len(strat), "n_distinct_polys": len(groups),
        "all_nonneg": len(failures) == 0,
        "n_zero_gap": sum(len(z) for z in zero),
        "exceptions": exceptions,
        "failures": failures, "rows": rows,
    }


def crossing_witnesses():
    """求 h>h* 时各 gap' 多项式的最小实根；返回最早交叉点与见证。"""
    strat = C.enumerate_static()
    groups = {}
    for s in strat:
        groups.setdefault(C.gap_poly(s), []).append(s)
    cands = []
    for g, who in groups.items():
        if all(x == 0 for x in g):
            continue
        expr = _expr(g)
        try:
            roots = sp.solve(sp.Poly(expr, H).as_expr(), H)
        except Exception:
            roots = []
        rz = []
        for r in roots:
            if r.is_real:
                try:
                    rz.append(float(r))
                except Exception:
                    pass
        pos = [x for x in rz if x > pc.H_STAR_FLOAT]
        if pos:
            cands.append({
                "root": min(pos), "poly": list(map(str, g)),
                "n": len(who),
                "example": [list(map(str, who[0]["design"])), list(who[0]["rule"])],
                "symbolic_roots": [str(sp.nsimplify(r)) for r in roots if r.is_real],
            })
    cands.sort(key=lambda z: z["root"])
    return cands


def run():
    win = certify_window(pc.H_STAR_LO, TWO_THIRDS)
    cands = crossing_witnesses()
    first = cands[0]["root"] if cands else None
    report = {
        "definition": "h_psi_prior = inf{h≥h*: ∃ 纯静态策略 σ, E_λ[σ](h) < ψ(h)}（先验期望，非域 sup）",
        "h_star": pc.H_STAR_DEC,
        "certified_window_h": f"[{pc.H_STAR_LO}, 2/3]（H_STAR_LO=0.6021 < h*）",
        "certified_window_kappa": f"[1+{pc.H_STAR_LO}, 5/3]",
        "prior_crossover_h": str(TWO_THIRDS),
        "prior_crossover_h_float": float(TWO_THIRDS),
        "first_crossing_root_float": first,
        "witnesses": cands[:6],
        "window": win,
        "note": "sup_σ ≥ E_λ[σ]；先验 gap'≥0 仅在 [h*,2/3] 上蕴含 sup_σ≥ψ。"
                "h>2/3 先验转负不等于域 sup 跌破 ψ（见 S3 对账）。",
    }
    return report


if __name__ == "__main__":
    HERE = os.path.dirname(os.path.abspath(__file__))
    rep = run()
    out = os.path.join(HERE, "prior_cert.json")
    json.dump(rep, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False,
              default=str)
    print(json.dumps({k: v for k, v in rep.items() if k != "window"},
                     indent=1, ensure_ascii=False))
    print("window all_nonneg:", rep["window"]["all_nonneg"],
          "failures:", len(rep["window"]["failures"]))
