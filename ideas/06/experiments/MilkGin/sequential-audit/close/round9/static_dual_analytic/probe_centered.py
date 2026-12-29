# -*- coding: utf-8 -*-
"""R9 探查 5：中心型（mean-value）区间求值对比粗扩张，看近紧策略能否转正。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)
import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import policy_E as pe  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV, iev  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
VV = [rigid.kkt_mu.t, rigid.kkt_mu.q0, rigid.kkt_mu.q]


def eval_modes(regime, hf, radius, dh):
    xf, _, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, _ = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh) if dh > 0 else IV(h0, h0)
    res = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    fam = fast_eval.optimize(hf)
    Lc = fam["L"]
    X = [IV(x0[k] - radius[k], x0[k] + radius[k]) for k in range(3)]
    mid = [X[k].center() for k in range(3)]
    subs_mid = {rigid.h: h0, VV[0]: mid[0], VV[1]: mid[1], VV[2]: mid[2]}
    rows = []
    for d, rule, e in pe.all_E():
        # 粗扩张
        subs_crude = {rigid.h: h_iv, VV[0]: X[0], VV[1]: X[1], VV[2]: X[2]}
        iv_c = iev(e, subs_crude)
        # 中心型：e(mid) + grad(mid)·(X-mid)
        em = iev(e, subs_mid)
        cb = IV(em.lo, em.lo)
        for j, v in enumerate(VV):
            dv = iev(e.diff(v), subs_mid)
            cb = cb + dv * (X[j] - mid[j])
        rows.append((float(iv_c.lo), float(cb.lo), float(em.lo), d, rule))
    rows.sort(key=lambda z: z[1])
    print(f"\n[{regime}] h={hf} incl={res['inclusion']} Lc={Lc:.5f} r={radius} dh={dh}")
    for clo, blo, em, d, rule in rows[:16]:
        print(f"   crude_lo={clo:.5f} cent_lo={blo:.5f} emid={em:.5f} gap_c={blo-Lc:+.5f} d={d} rule={rule}")
    n_cent = sum(1 for _, blo, _, _, _ in rows[12:] if blo >= Lc)
    print(f"   中心型非紧(>12) slack>=Lc: {n_cent}/{len(rows)-12}")


for reg, hs, rad, dh in [
    ("II", [0.80, 0.85, 0.90, 0.95, 1.00], (0.001, 0.0005, 0.0006, 0.005), 0.001),
    ("II", [0.80, 0.85], (0.0005, 0.00025, 0.0003, 0.0025), 0.0),
]:
    for hf in hs:
        eval_modes(reg, hf, rad, dh)
