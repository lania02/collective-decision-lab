# -*- coding: utf-8 -*-
"""R7 扩充有理点：族内优化 -> 有理化 -> LP 网格对照 -> Fraction 精确复核，写 cert_points.json。"""
import os, sys, json, itertools
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R5 = os.path.join(EXP, "close", "round5")
sys.path.insert(0, os.path.join(EXP, "static"))
sys.path.insert(0, R5)
import certify_static as cs  # noqa: E402
import static_prior_boundary2 as spb  # noqa: E402
import static_best_prior as sbp  # noqa: E402
import fast_eval  # noqa: E402

C = F(1, 5)
POINTS = ["1.65", "1.66", "1.68", "1.69", "1.70", "1.71", "1.72", "1.74",
          "1.75", "1.76", "1.78", "1.79", "1.80", "1.82", "1.85", "1.90",
          "1.95", "2.00"]


def feasibility(r, k):
    if any(x < 0 or x > 1 for x in r):
        return False
    r1, r2, r3 = r
    return max(1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2) <= k + F(1, 10**9)


def lp_ref(k):
    W = spb.worlds(k, N=48)
    E, _ = sbp.Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw + 1); cobj[-1] = -1
    res = linprog(cobj, A_ub=np.hstack([-E, np.ones((ns, 1))]), b_ub=np.zeros(ns),
                  A_eq=[[1.0] * nw + [0]], b_eq=[1.0],
                  bounds=[(0, None)] * nw + [(None, None)], method="highs")
    return float(res.x[-1] / 0.2)


def solve_one(ks):
    k = F(ks); h = k - 1; hf = float(h)
    o = fast_eval.optimize(hf)
    Tr = F(o["t"]).limit_denominator(200)
    Q0r = F(o["q0"]).limit_denominator(200)
    Qr = F(o["q"]).limit_denominator(1000)
    worlds = [[h, Tr, Tr], [Tr, h, Tr], [Tr, Tr, h], [Q0r, Q0r, Q0r]]
    wts = [((1 - Qr) / 3), ((1 - Qr) / 3), ((1 - Qr) / 3), Qr]
    feas = all(feasibility(r, k) for r in worlds)
    chamber = (Tr <= h) and (Q0r <= h) and (Q0r < F(1, 2)) and (0 <= Tr <= 1) and (0 <= Q0r <= 1)
    L, info = cs.lower_bound_exact(worlds, wts)
    regs = [cs.regret_vec(r) for r in worlds]
    n_tie = 0
    for d in cs.designs_all():
        n_out = 3 if d[0] == d[1] else 4
        Ps = [cs.out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += wts[w] * e
            if ev == L:
                n_tie += 1
    ref = lp_ref(float(k))
    return dict(
        kappa=ks, kappa_float=float(k), h=str(h),
        t=str(Tr), q0=str(Q0r), q=str(Qr),
        t_float=o["t"], q0_float=o["q0"], q_float=o["q"],
        L_c_str=str(L / C), L_c_float=float(L / C),
        lp_L_c=ref, diff_lp=abs(float(L / C) - ref),
        feasible=bool(feas), chamber=bool(chamber), n_tie=n_tie,
        worlds=[[str(x) for x in w] for w in worlds],
        weights=[str(x) for x in wts],
        design=list(map(str, info[0])), rule=list(map(str, info[1])))


def main():
    out = {"model": "R7 static dual family: 3 orbit (h,t,t) + 1 diagonal (q0,q0,q0); F unit=regret/c",
           "c": "1/5", "points": {}}
    for ks in POINTS:
        rec = solve_one(ks)
        out["points"][ks] = rec
        print(f"k={ks}: L/c={rec['L_c_float']:.6f} LP={rec['lp_L_c']:.6f} diff={rec['diff_lp']:.2e} "
              f"t={rec['t']} q0={rec['q0']} q={rec['q']} tie={rec['n_tie']} feas={rec['feasible']}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "cert_points.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
