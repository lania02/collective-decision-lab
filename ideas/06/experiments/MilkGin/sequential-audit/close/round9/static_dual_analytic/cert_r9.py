# -*- coding: utf-8 -*-
"""R9 区间证书核验：对一串覆盖中心逐个复算严格 Krawczyk + 腔室 + 区间枚举。

全部结论性算术为 Fraction；float 仅用于 scipy 候选根与中心对照。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import family_r9 as fm  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}


def verify_center(regime, hf, radius, dh, slack_tol=F(0)):
    """复算单个中心。返回 dict；`ok` 汇总包含/腔室/下界/非紧 slack。"""
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh) if dh > 0 else IV(h0, h0)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    ok_ch, msgs, _ = fm.chamber_check(x0, radius, h_iv)
    fam = fast_eval.optimize(hf)
    Lc = fam["L"]
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    ties, nontie = fm.classify(entries, Lc)
    L0 = fm.lower_bound(entries)
    slack = [lo - F(Lc) for _, _, lo, _ in nontie]
    min_slack = min(slack) if slack else F(0)
    ok = (kr["inclusion"] and ok_ch and L0 > 0 and min_slack >= slack_tol)
    return dict(
        h=str(h0), hf=hf, root=[str(v) for v in x0],
        inclusion=kr["inclusion"], in_box=kr["in_box"],
        contraction=kr["contraction"], chamber=ok_ch, chamber_msgs=msgs,
        Lc=Lc, L0=str(L0), n_tie=len(ties), n=len(entries),
        min_slack=str(min_slack),
        slack_ok=bool(min_slack >= slack_tol),
        lb_ok=bool(L0 > 0),
        ok=bool(ok),
        tie=[[list(d), list(r)] for d, r, _, _ in ties],
    )


def verify_interval(regime, centers, radius, dh, slack_tol=F(0)):
    """逐中心复算 + 覆盖连续性检查。centers: list[float]。"""
    results = []
    for hf in centers:
        results.append(verify_center(regime, hf, radius, dh, slack_tol))
    # 覆盖连续性：相邻中心 h 区间相接（h_{i+1}-h_i <= 2dh）
    overlap = all(centers[i + 1] - centers[i] <= 2 * dh + 1e-12
                  for i in range(len(centers) - 1))
    L0_min = min(F(r["L0"]) for r in results)
    return dict(
        regime=regime, centers=[str(c) for c in centers],
        dh=dh, radius=list(radius), overlap=bool(overlap),
        L0_min=str(L0_min),
        regret_lb=str(L0_min / 5),
        all_ok=bool(overlap and all(r["ok"] for r in results)),
        results=results,
    )
