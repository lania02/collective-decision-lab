# -*- coding: utf-8 -*-
"""R7 档位切换点细网格 LP：纯轨道/档 I、档 I/档 II。
对每个测试 κ：边界网格 LP -> 有理化 -> Fraction 复核 -> 记录活动规则与对角权重。
"""
import os, sys, json
import numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R5 = os.path.join(EXP, "close", "round5")
sys.path.insert(0, os.path.join(EXP, "static"))
sys.path.insert(0, R5)

import certify_static as cs  # noqa: E402
import static_prior_boundary2 as spb  # noqa: E402
import static_best_prior as sbp  # noqa: E402

C = Fr(1, 5)

# 切换候选：纯轨道->档 I (1.68,1.69,1.70)；档 I->档 II (1.78,1.785,1.79,1.795,1.80)
TESTS = ["1.68", "1.69", "1.70", "1.78", "1.785", "1.79", "1.795", "1.80"]


def rx(x, den=200):
    return Fr(x).limit_denominator(den)


def classify_rule(rule, design):
    if design[0] == design[1]:
        return "pure-orbit"
    r = tuple(rule)
    if r in [(3, 2, 1, 0), (0, 2, 1, 0), (0, 3, 1, 0), (2, 3, 1, 0),
             (0, 1, 2, 0), (1, 3, 2, 0), (1, 2, 3, 0), (3, 1, 2, 0)]:
        return "regime-I"
    if r in [(3, 2, 1, 1), (3, 2, 1, 2), (0, 2, 1, 1), (0, 2, 1, 2),
             (0, 3, 1, 1), (0, 3, 1, 2), (2, 3, 1, 1), (2, 3, 1, 2)]:
        return "regime-II"
    return f"other:{r}"


def run(ks, N=48):
    k = float(ks)
    W = spb.worlds(k, N=N)
    E, _ = sbp.Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw + 1); cobj[-1] = -1
    Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
    Aeq = np.zeros((1, nw + 1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * nw + [(None, None)], method="highs")
    lam = res.x[:nw]; v = res.x[-1]
    sup = np.where(lam > 1e-8)[0]
    worlds, wts = [], []
    diag_w = 0.0
    for i in sup:
        w = [rx(float(x)) for x in W[i]]
        ww = rx(float(lam[i]), 1000)
        worlds.append(w); wts.append(ww)
        if all(abs(float(x) - float(w[0])) < 1e-6 for x in w):
            diag_w += float(lam[i])
    s = sum(wts); wts = [w / s for w in wts]
    L, info = cs.lower_bound_exact(worlds, wts) if worlds else (None, None)
    regime = classify_rule(info[1], info[0]) if info else "n/a"
    return dict(kappa=ks, kappa_float=k, lp_L_c=float(v / 0.2),
                exact_L_c=float(L / C) if L else None,
                n_support=len(worlds), diag_weight=diag_w,
                design=list(map(str, info[0])) if info else None,
                rule=list(map(str, info[1])) if info else None,
                regime=regime,
                worlds=[[str(x) for x in w] for w in worlds],
                weights=[str(w) for w in wts])


def family_active(ks):
    """族内连续优化后，枚举全部取等策略，报告 11 分支动作（rule[3]）分布。"""
    import fast_eval
    k = float(ks)
    o = fast_eval.optimize(k - 1)
    E, meta = fast_eval.all_E(k - 1, o["t"], o["q0"], o["q"])
    lo = E.min()
    acts = [(meta[i][0], meta[i][1]) for i in np.where(E <= lo + 1e-8)[0]]
    a11 = sorted({int(r[3]) for _, r in acts if len(r) == 4})
    cross = [r for _, r in acts if len(r) == 4]
    return dict(t=o["t"], q0=o["q0"], q=o["q"], L=o["L"], n_active=len(acts),
                action_11=a11, rules=[[list(d), list(r)] for d, r in acts])


def main():
    out = {}
    for ks in TESTS:
        rec = run(ks)
        fam = family_active(ks)
        rec["family"] = fam
        # 族内判别：11 分支动作 0 -> I；含 1/2 -> II
        rec["family_regime"] = "regime-II" if any(a in (1, 2) for a in fam["action_11"]) else "regime-I"
        out[ks] = rec
        print(f"k={ks}: LP/c={rec['lp_L_c']:.6f} diag={rec['diag_weight']:.4f} "
              f"lp_rule={rec['rule']} | family q={fam['q']:.4f} 11act={fam['action_11']} "
              f"family_regime={rec['family_regime']} n={fam['n_active']}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "switch_lp.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
