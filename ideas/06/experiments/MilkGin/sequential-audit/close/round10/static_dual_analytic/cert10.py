# -*- coding: utf-8 -*-
"""R10 区间证书核验：逐中心严格 Krawczyk + 腔室 + 中心型区间枚举 + 严格活动集判定。

结论性算术全部 Fraction；float 仅用于 scipy 候选根、fast_eval 活动集种子与中心对照。
盒分档：B（标准收紧）/ C（紧）/ D（最紧），逐档回退找包含成立的最宽盒。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import family10 as fm  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
TIERS = {
    "B": ((0.0005, 0.00025, 0.0003, 0.0025), 0.005),
    "C": ((0.0002, 0.0001, 0.00012, 0.001), 0.005),
    "D": ((0.0001, 0.00005, 0.00006, 0.0005), 0.005),
}
TIER_ORDER = ["B", "C", "D"]


def active_seed(hf):
    o = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, o["t"], o["q0"], o["q"])
    seed = [meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9]
    return o, seed


def verify_center(regime, hf, tier="B", slack_tol=F(0)):
    """复算单个中心。返回 dict；ok 汇总包含/腔室/下界/活动集保持。"""
    radius, dh = TIERS[tier]
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    ok_ch, msgs, _ = fm.chamber_check(x0, radius, h_iv)
    fam, seed = active_seed(hf)
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    cl = fm.strict_classify(entries, seed)
    L0, L1, tie_level = cl["L0"], cl["L1"], cl["tie_level"]
    nontie = cl["above"] + cl["indeterminate"] + cl["below"]
    slack_vals = [lo - tie_level for _, _, lo, _ in nontie]
    min_slack = min(slack_vals) if slack_vals else F(0)
    slack_ok = (len(cl["below"]) == 0 and len(cl["indeterminate"]) == 0
                and min_slack >= slack_tol)
    # R9 口径中心诊断 slack：非种子策略 lo − Lc（float 最优值），仅诊断，不进结论链。
    center_slack = min(float(lo - fam["L"]) for _, _, lo, _ in nontie) if nontie else 0.0
    center_slack_ok = center_slack >= 0.0
    lb_ok = L0 > 0
    # 证书通过：包含 + 腔室 + 严格下界 + 严格区间活动集保持。
    ok = bool(kr["inclusion"] and ok_ch and lb_ok and slack_ok)
    # 保守 FULL：再要求中心诊断 slack 非负（活动集在盒上稳定，口径同 R9）。
    preservation = bool(ok and center_slack_ok)
    return dict(
        h=str(h0), hf=hf, regime=regime, tier=tier, radius=list(radius), dh=dh,
        root=[str(v) for v in x0],
        inclusion=kr["inclusion"], in_box=kr["in_box"],
        contraction=kr["contraction"], chamber=ok_ch, chamber_msgs=msgs,
        Lc=fam["L"], L0=str(L0), L1=str(L1),
        tie_level=str(tie_level),
        n_tie=len(cl["ties"]), n_above=len(cl["above"]),
        n_indet=len(cl["indeterminate"]), n_below=len(cl["below"]),
        min_slack=str(min_slack),
        center_slack=center_slack, center_slack_ok=bool(center_slack_ok),
        slack_ok=bool(slack_ok), lb_ok=bool(lb_ok), ok=ok, preservation=preservation,
        tie=[[list(d), list(r)] for d, r, _, _ in cl["ties"]],
        indet=[[list(d), list(r), str(lo), str(hi)] for d, r, lo, hi in cl["indeterminate"]],
    )


def verify_center_fallback(regime, hf, slack_tol=F(0)):
    """按 B→C→D 回退；返回第一个 inclusion 成立的档的结果（含未过标记）。"""
    last = None
    for tier in TIER_ORDER:
        res = verify_center(regime, hf, tier, slack_tol)
        last = res
        if res["inclusion"]:
            return res
    return last


def verify_interval(regime, centers, tier="B", slack_tol=F(0)):
    results = [verify_center(regime, hf, tier, slack_tol) for hf in centers]
    overlap = all(centers[i + 1] - centers[i] <= 2 * TIERS[tier][1] + 1e-12
                  for i in range(len(centers) - 1))
    L0_min = min(F(r["L0"]) for r in results)
    return dict(
        regime=regime, centers=[str(c) for c in centers], tier=tier,
        dh=TIERS[tier][1], radius=list(TIERS[tier][0]), overlap=bool(overlap),
        L0_min=str(L0_min), regret_lb=str(L0_min / 5),
        all_lb=bool(overlap and all(r["ok"] for r in results)),
        all_preservation=bool(overlap and all(r["preservation"] for r in results)),
        results=results,
    )
