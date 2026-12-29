# -*- coding: utf-8 -*-
"""R6 scratch：一般 kappa 静态对偶 LP 扫描（边界密集世界集），有理化后 Fraction 精确复核。
复用 R5 的 static_prior_boundary2.worlds / static_best_prior.Emat / certify_static.lower_bound_exact。
只写本目录；不改已跟踪文件。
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

# 8–12 个有理/浮点点，覆盖 [1.65, 2]
KS = ["1.65", "1.68", "1.7", "1.72", "1.75", "1.78", "1.8", "1.85", "1.9", "2"]


def feasibility(r, k):
    r1, r2, r3 = r
    return (all(0 <= x <= 1 for x in r)
            and max(1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2) <= k + 1e-9)


def rx(x, den=200):
    return Fr(x).limit_denominator(den)


def classify(world, h):
    """返回 ('orbit', perm) / ('diag',) / ('other',)."""
    w = [float(x) for x in world]
    diag = all(abs(x - w[0]) < 1e-6 for x in w)
    if diag:
        return ("diag",)
    # orbit: one coord ~ h, other two equal
    hi = max(range(3), key=lambda i: w[i])
    others = [i for i in range(3) if i != hi]
    if abs(w[hi] - h) < 1e-6 and abs(w[others[0]] - w[others[1]]) < 1e-6:
        return ("orbit", hi, w[others[0]])
    return ("other", w)


def main():
    out = {}
    for ks in KS:
        k = float(ks)
        h = k - 1
        W = spb.worlds(k, N=48)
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
        for i in sup:
            worlds.append([rx(float(x)) for x in W[i]])
            wts.append(rx(float(lam[i]), 1000))
        s = sum(wts); wts = [w / s for w in wts]
        ok = all(feasibility([float(x) for x in w], k) for w in worlds)
        L, info = cs.lower_bound_exact(worlds, wts)

        rec = dict(
            kappa=ks, kappa_float=k, h=str(Fr(h).limit_denominator(1000)),
            lp_val_c=float(v / 0.2), L_c_str=str(L / C), L_c_float=float(L / C),
            feasible=bool(ok), n_support=len(worlds),
            worlds=[[str(x) for x in w] for w in worlds],
            weights=[str(w) for w in wts],
            design=list(map(str, info[0])), rule=list(map(str, info[1])),
        )
        # 结构归并
        orbit, diag = [], []
        for w, ww in zip(worlds, wts):
            c = classify([float(x) for x in w], h)
            if c[0] == "orbit":
                tcoord = str(w[next(i for i in range(3) if i != c[1])])
                orbit.append((c[1], tcoord, str(ww)))
            elif c[0] == "diag":
                diag.append((str(w[0]), str(ww)))
        rec["orbit_summary"] = orbit
        rec["diag_summary"] = diag
        out[ks] = rec
        print(f"k={ks}: LP/c={v/0.2:.6f} exact L/c={float(L/C):.6f} supp={len(worlds)} "
              f"design={info[0]} rule={info[1]}")
        for w, ww in zip(worlds, wts):
            print("    ", [str(x) for x in w], str(ww))

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "explore_lp.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
