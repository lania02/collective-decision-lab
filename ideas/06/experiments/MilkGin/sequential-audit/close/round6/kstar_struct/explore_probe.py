# -*- coding: utf-8 -*-
"""[探索/非证书] h_q 附近机制数值与精确诊断，供 RESULT 与证书脚本定标。

只读 R5 模块；产物写本目录。不做 git 操作。
"""
import os, sys, itertools, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)

import certify_static as cstat  # noqa: E402
import certify_seq as cseq  # noqa: E402
from window_zero_gap import seq_E_poly, gap_poly, PSI  # noqa: E402
import seq_platform_cont as spc  # noqa: E402

G_POLY = (F(5, 81), F(5, 27), F(-4, 9), F(0))
H_Q = (5 + 105 ** 0.5) / 24


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def G(h):
    return F(5, 81) + F(5, 27) * h - F(4, 9) * h * h


def main():
    # 1. 枚举 6912 纯顺序策略，找 gap'=G 的极限策略
    lim = []
    allg = {}
    for c1 in range(3):
        for k20 in range(3):
            for k21 in range(3):
                for acts in itertools.product(range(4), repeat=4):
                    g = gap_poly(seq_E_poly(c1, k20, k21, acts))
                    allg.setdefault(g, []).append((c1, k20, k21, acts))
                    if g == G_POLY:
                        lim.append((c1, k20, k21, acts))
    print(f"n distinct gap polys: {len(allg)}; G-poly strategies: {len(lim)}")
    for s in lim:
        print("  ", s)

    # 2. 有理 h 点上轨道先验的 L_s / L_q / ψ / G（Fraction 精确）
    CF = F(1, 5)
    rows = []
    for hh in [F(127, 200), F(255, 400), F(16, 25), F(5, 8)]:
        worlds = [[hh, F(1, 3), F(1, 3)], [F(1, 3), hh, F(1, 3)],
                  [F(1, 3), F(1, 3), hh]]
        w = [F(1, 3)] * 3
        Ls, info = cstat.lower_bound_exact(worlds, w)
        Lq, _, _ = cseq.backward_induction(worlds, w)
        ps = psi(hh); gg = G(hh)
        # Ls/Lq 为 acc 单位；ψ/G 为 F 单位，比较时乘 C
        row = dict(h=str(hh), hf=float(hh),
                   Ls_c=float(Ls / CF), Lq_c=float(Lq / CF),
                   psi_c=float(ps), G=float(gg),
                   Ls_eq_psi=(Ls == CF * ps),
                   Lq_eq_psi_plus_G=(Lq == CF * (ps + gg)),
                   separates=bool(Lq < Ls),
                   Ls_minus_Lq_c=float((Ls - Lq) / CF))
        rows.append(row)
        print(f"h={hh} Ls/c={row['Ls_c']:.6f} Lq/c={row['Lq_c']:.6f} "
              f"psi={row['psi_c']:.6f} G={row['G']:+.6f} Ls=psi:{row['Ls_eq_psi']} "
              f"Lq=psi+G:{row['Lq_eq_psi_plus_G']} sep={row['separates']}")

    # 3. h=h_q 与 h=0.636 的 LP 对偶支撑（float，非证书）
    import numpy as np
    from scipy.optimize import linprog
    import cutplane_seq as cp
    import probe_gap as pg

    dual_rows = []
    for k in [float(1 + F(H_Q).limit_denominator(10**12)), 1.636, 1.64]:
        W = pg.world_candidates(k)
        rows = np.zeros((len(W), cp.NV))
        reg = cp.reg_vec(W)
        for i in range(len(W)):
            rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        z = res.x
        pi = res.ineqlin.marginals
        sup = cp.batch_E(z, W)
        supmax = sup.max()
        support = [(float(W[i][0]), float(W[i][1]), float(W[i][2]),
                    float(pi[i]), float(sup[i]))
                   for i in range(len(W)) if abs(pi[i]) > 1e-7]
        dual_rows.append(dict(kappa=float(k), lp_c=res.fun / 0.2,
                              n_support=len(support),
                              support=support[:12],
                              tight_max=float(supmax - res.fun)))
        print(f"k={k:.5f} LP/c={res.fun/0.2:.6f} support={len(support)} "
              f"tight_max={float(supmax-res.fun):+.2e}")
        for s in support[:8]:
            print("   ", [round(x, 4) for x in s])

    out = dict(G_poly_strategies=[[int(s[0]), int(s[1]), int(s[2]),
                                  list(map(int, s[3]))] for s in lim],
               n_distinct_gap_polys=len(allg), rational=rows, dual=dual_rows)
    json.dump(out, open(os.path.join(HERE, 'explore_probe.json'), 'w'),
              indent=1, default=str)


if __name__ == "__main__":
    main()
