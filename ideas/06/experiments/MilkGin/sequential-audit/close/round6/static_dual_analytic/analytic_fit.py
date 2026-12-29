# -*- coding: utf-8 -*-
"""候选族连续优化 + 有理化 + Fraction 精确复核，产出 dual_analytic.json。

族（F 单位 = 悔损/c）：
  轨道世界 W1=(h,t,t), W2=(t,h,t), W3=(t,t,h)，各权 (1-q)/3；
  对角世界 W4=(q0,q0,q0)，权 q；h=κ-1。
对每个 κ：族内 Nelder-Mead 求 (t,q0,q) 使 min_σ E_σ 最大 -> 有理化 ->
certify_static.lower_bound_exact 精确枚举复核（960 策略）。
"""
import os, sys, json, itertools
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402

import fast_eval  # noqa: E402

KS = ["1.65", "1.68", "1.7", "1.72", "1.75", "1.78", "1.8", "1.85", "1.9", "2"]
C = F(1, 5)


def feasibility(r, k):
    if any(x < 0 or x > 1 for x in r):
        return False
    r1, r2, r3 = r
    return max(1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2) <= k + F(1, 10**9)


def solve_one(ks):
    k = F(ks)
    h = k - 1
    hf = float(h)
    o = fast_eval.optimize(hf)
    t, q0, q = o["t"], o["q0"], o["q"]
    # 有理化
    Tr = F(t).limit_denominator(200)
    Q0r = F(q0).limit_denominator(200)
    Qr = F(q).limit_denominator(1000)
    worlds = [[h, Tr, Tr], [Tr, h, Tr], [Tr, Tr, h], [Q0r, Q0r, Q0r]]
    wts = [((1 - Qr) / 3), ((1 - Qr) / 3), ((1 - Qr) / 3), Qr]
    feas = all(feasibility(r, k) for r in worlds)
    #  chamber 条件
    chamber = (Tr <= h) and (Q0r <= h) and (Q0r < F(1, 2)) and (0 <= Tr <= 1) and (0 <= Q0r <= 1)
    L, info = cs.lower_bound_exact(worlds, wts)
    # 活动策略（精确）
    regs = [cs.regret_vec(r) for r in worlds]
    active = []
    best = L
    for d in cs.designs_all():
        n_out = 3 if d[0] == d[1] else 4
        Ps = [cs.out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += wts[w] * e
            if ev == best:
                active.append([list(d), list(rule)])
    # 最近非活动间隙（acc 单位，F 单位展示）
    return dict(
        kappa=ks, kappa_float=float(k), h=str(h),
        t=str(Tr), q0=str(Q0r), q=str(Qr),
        t_float=t, q0_float=q0, q_float=q,
        L_c_str=str(L / C), L_c_float=float(L / C),
        feasible=bool(feas), chamber=bool(chamber),
        n_support=4,
        worlds=[[str(x) for x in w] for w in worlds],
        weights=[str(x) for x in wts],
        design=list(map(str, info[0])), rule=list(map(str, info[1])),
        active_exact=active,
        n_active=len(active),
        numeric_opt=dict(t=o["t"], q0=o["q0"], q=o["q"], L=o["L"]),
    )


def main():
    out = {"model": "static 2-audit dual family: 3 orbit (h,t,t) + 1 diagonal (q0,q0,q0); F unit=regret/c",
           "c": "1/5", "h_def": "h=kappa-1", "points": {}}
    for ks in KS:
        rec = solve_one(ks)
        out["points"][ks] = rec
        print(f"k={ks}: L/c={rec['L_c_float']:.6f} t={rec['t']} q0={rec['q0']} q={rec['q']} "
              f"feas={rec['feasible']} chamber={rec['chamber']} active={rec['n_active']}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "dual_analytic.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
