# -*- coding: utf-8 -*-
"""R12 诊断探针：h=0.799~0.805 邻域最薄非紧策略明细 + 扩展细档（G/H）包含状态。

非证书链脚本；float 仅候选根/种子/中心对照，区间端点 Fraction。
复用 R11 链路：kkt_mu(R8) / rigid(R9) / fast_eval(R8) / family11(R11)。
"""
import os, sys, time
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9); sys.path.insert(0, R11)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import fast_eval  # noqa: E402
import family11 as fm  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}

# 扩展档：(r(t), r(q0), r(q), r(mu), dh)；G/H 在 F 基础上再减半 dh 与参数半径
TIERS = {
    "B": ((0.0005, 0.00025, 0.0003, 0.0025), 0.005),
    "D": ((0.0001, 0.00005, 0.00006, 0.0005), 0.005),
    "E": ((0.0001, 0.00005, 0.00006, 0.0005), 0.0025),
    "F": ((0.0001, 0.00005, 0.00006, 0.0005), 0.00125),
    "G": ((0.00005, 0.000025, 0.00003, 0.00025), 0.000625),
    "H": ((0.000025, 0.0000125, 0.000015, 0.000125), 0.0003125),
}


def inspect(regime, hf, tier):
    radius, dh = TIERS[tier]
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    h_iv = IV(hf - dh, hf + dh)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    ok_ch, msgs, _ = fm.chamber_check(x0, radius, h_iv)
    fam = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, fam["t"], fam["q0"], fam["q"])
    seed = {meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9}
    seed = {(tuple(d), tuple(int(x) for x in r)) for d, r in seed}
    entries = fm.enumerate_E_centered(x0, radius, h_iv)
    cl = fm.strict_classify(entries, seed)
    nontie = cl["above"] + cl["indeterminate"] + cl["below"]
    nontie.sort(key=lambda z: z[2])
    worst = nontie[0]
    d, rule, lo, hi = worst
    cen = (lo + hi) / 2
    return dict(incl=kr["inclusion"], ch=ok_ch, n_tie=len(cl["ties"]),
                L0=float(cl["L0"]), Lc=fam["L"],
                lo=float(lo), hi=float(hi), cen=float(cen),
                hw=float((hi - lo) / 2),
                cen_slack=float(cen - fam["L"]), lo_slack=float(lo - fam["L"]),
                n_below=len(cl["below"]), n_indet=len(cl["indeterminate"]),
                worst=(d, rule), root=xf, cost=cost)


if __name__ == "__main__":
    hs = [float(x) for x in sys.argv[1:]] or [0.799, 0.800, 0.801, 0.8025, 0.80375, 0.805]
    for hf in hs:
        o = fast_eval.optimize(hf)
        regime = "II" if o["q"] > 1e-9 and len(o["active"]) >= 12 else "I"
        # 以 fast_eval 活动集大小判定族内档位，KKT 系统仍按 II/I 模板分别试
        print(f"\n=== h={hf} 族内 L={o['L']:.5f} q={o['q']:.5f} nactive={len(o['active'])}")
        for reg in ("I", "II"):
            for tier in ("D", "F", "G", "H"):
                t0 = time.time()
                try:
                    r = inspect(reg, hf, tier)
                    print(f"  [{reg}] {tier} {time.time()-t0:.1f}s incl={r['incl']} ch={r['ch']} "
                          f"tie={r['n_tie']} below={r['n_below']} indet={r['n_indet']} "
                          f"cen_slack={r['cen_slack']:+.5f} lo_slack={r['lo_slack']:+.5f} "
                          f"hw={r['hw']:.5f} worst={r['worst']}", flush=True)
                except Exception as e:
                    print(f"  [{reg}] {tier} EXC {type(e).__name__}: {e}", flush=True)
