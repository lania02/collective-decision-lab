# -*- coding: utf-8 -*-
"""R9 覆盖扫描：严格有理逆 Krawczyk + 腔室 + 区间 E 枚举，写 coverage_r9.json。

float 仅用于候选根与中心对照；包含判定、区间端点、L0 均为 Fraction。
"""
import os, sys, json
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import family_r9 as fm  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
RADIUS = (0.001, 0.0005, 0.0006, 0.005)
DH = 0.005


def scan(regime, hs):
    out = {}
    for hf in hs:
        xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
        h0, x0 = rigid.exact_root(hf, xf)
        J0 = rigid.exact_J(regime, h0, x0)
        Y, det = rigid.exact_inv(J0)
        h_iv = IV(hf - DH, hf + DH)
        kr = rigid.krawczyk(regime, h0, x0, RADIUS, h_iv=h_iv, Y=Y, J0=J0)
        ok_ch, msgs, X = fm.chamber_check(x0, RADIUS, h_iv)
        fam = fast_eval.optimize(hf)
        Lc = fam["L"]
        entries_c = fm.enumerate_E_centered(x0, RADIUS, h_iv)
        entries_x = fm.enumerate_E(x0, RADIUS, h_iv)
        ties, nontie = fm.classify(entries_c, Lc)
        L0 = fm.lower_bound(entries_c)
        slack_c = [float(lo - Lc) for _, _, lo, _ in nontie]
        slack_x = [float(lo - Lc) for _, _, lo, _ in fm.classify(entries_x, Lc)[1]]
        rec = dict(
            root=[str(v) for v in x0], h=str(h0), radius=list(RADIUS), dh=DH,
            inclusion=kr["inclusion"], in_box=kr["in_box"],
            contraction=kr["contraction"], g0=kr["g0"],
            chamber=ok_ch, chamber_msgs=msgs,
            Lc=Lc, L0=str(L0), n_tie=len(ties), n=len(entries_c),
            min_nontie_slack_cent=(min(slack_c) if slack_c else None),
            median_nontie_slack_cent=(float(np.median(slack_c)) if slack_c else None),
            min_nontie_slack_crude=(min(slack_x) if slack_x else None),
            tie=[[list(d), list(r)] for d, r, _, _ in ties],
        )
        out[str(hf)] = rec
        print(f"[{regime}] h={hf}: incl={kr['inclusion']} chamber={ok_ch} "
              f"contract={np.round(kr['contraction'],3)} L0={float(L0):.5f} "
              f"tie={len(ties)} min_cent={rec['min_nontie_slack_cent']}")
    return out


def main():
    hs_ii = [round(0.80 + 0.01 * i, 2) for i in range(21)]
    hs_i = [0.70, 0.72, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79]
    out = {"note": "严格有理逆 Krawczyk；Fraction 区间端点；float 仅候选根/中心对照。",
           "radius": list(RADIUS), "dh": DH, "II": scan("II", hs_ii), "I": scan("I", hs_i)}
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "coverage_r9.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
