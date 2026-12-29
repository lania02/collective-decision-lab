# -*- coding: utf-8 -*-
"""Scratch probe: 在 h_q 附近，极限 6 条顺序策略的 sup_{D(1+h)} 悔损是否等于其轨道值 ψ(h)+G(h)。

G(h) = 5/81 + (5/27)h − (4/9)h²，根 h_q=(5+√105)/24。
若 sup = ψ(h)+G(h) 且 G<0 (h>h_q) ⇒ gap(κ) ≥ −G(h) > 0，κ* = 1+h_q。
"""
import os, sys, itertools, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(HERE)
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'), os.path.join(EXP, 'static')):
    sys.path.insert(0, p)
from window_zero_gap import seq_E_poly, gap_poly  # noqa

H_Q = (5 + 105 ** 0.5) / 24


def accF(r, a):
    r1, r2, r3 = r
    d = [r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2]
    if a == 0:
        return 1 - d[0]
    return 1 - d[a]


def R_F(r, a):
    vals = [accF(r, b) for b in range(4)]
    return max(vals) - vals[a]


def strat_regret(strat, r):
    c1, k20, k21, acts = strat
    tot = 0.0
    for x1 in (0, 1):
        p1 = r[c1] if x1 == 1 else 1 - r[c1]
        k2 = k21 if x1 == 1 else k20
        for x2 in (0, 1):
            p2 = r[k2] if x2 == 1 else 1 - r[k2]
            a = acts[2 * x1 + x2]
            tot += p1 * p2 * R_F(r, a)
    return tot


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def G(h):
    return 5 / 81 + 5 * h / 27 - 4 * h * h / 9


def feas(r, h):
    r1, r2, r3 = r
    d = [r1 + r2 + r3, 1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2]
    return max(d) <= 1 + h + 1e-12


def sup_grid(strat, h, N=180):
    # 3D grid on D(1+h); coordinates ordered
    best = (-1, None)
    pts = [i / N for i in range(N + 1)]
    for r1 in pts:
        for r2 in pts:
            for r3 in pts:
                r = (r1, r2, r3)
                if not feas(r, h):
                    continue
                v = strat_regret(strat, r)
                if v > best[0]:
                    best = (v, r)
    return best


def main():
    # find the 6 strategies with limiting poly G
    Gpoly = (F(5, 81), F(5, 27), F(-4, 9), F(0))
    lim = []
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    if gap_poly(seq_E_poly(c1, k20, k21, acts)) == Gpoly:
                        lim.append((c1, k20, k21, acts))
    print("limiting strategies (G):", lim)
    out = {"limiting": lim, "probe": []}
    for h in [H_Q + 1e-6, 0.636, 0.638, 0.64]:
        ph = psi(h)
        row = {"h": h, "psi": ph, "G": G(h), "orbit_val": ph + G(h), "strats": []}
        for s in lim:
            best_v, best_r = sup_grid(s, h, N=90)
            row["strats"].append({"strat": list(map(int, s[:3])) + [list(map(int, s[3]))],
                                  "sup_grid": best_v, "argmax": best_r,
                                  "orbit_val": ph + G(h),
                                  "sup_minus_orbit": best_v - (ph + G(h))})
        out["probe"].append(row)
        print(json.dumps(row)[:1500])
    json.dump(out, open(os.path.join(HERE, "probe_hq.json"), "w"), indent=1)


if __name__ == "__main__":
    main()