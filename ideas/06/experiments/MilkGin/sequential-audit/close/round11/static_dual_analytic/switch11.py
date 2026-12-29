# -*- coding: utf-8 -*-
"""R11 切换点：κ_entry（q 0→正）与 κ_switch（I→II）细网格 + 区间符号检验。

分层：
  - 数值层（float 优化器，仅定位）：fast_eval.optimize 的 q / 活动集 a11；
  - 严格层（Fraction 区间端点）：KKT 族根 q 盒区间符号、Krawczyk 包含状态。
未闭合项在 RESULT.md 标注 OPEN；本脚本不产生"已证"切换点结论。
"""
import os, sys, json
import numpy as np
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu, rigid, fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
QB_R = 0.0003       # R10 q 盒半径
QB_R_FINE = 0.0001  # 细 q 盒半径（用于逼近 1.696 附近符号）


def kkt_q_sign(regime, hf, qb=QB_R):
    """KKT 族根 q 区间符号 + 包含状态。lo>0→positive；hi≤0→zero；否则 straddle。"""
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    radius = (0.0005, 0.00025, qb, 0.0025)
    h_iv = IV(hf - 0.005, hf + 0.005)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    qlo = x0[2] - F(qb)
    qhi = x0[2] + F(qb)
    sign = "positive" if qlo > 0 else ("zero" if qhi <= 0 else "straddle")
    return dict(q_center=float(x0[2]), q_lo=str(qlo), q_hi=str(qhi),
                sign=sign, cost=float(cost), inclusion=kr["inclusion"],
                root=[str(v) for v in x0])


def entry_grid():
    out = {}
    for k in np.arange(1.690, 1.7021, 0.0005):
        hf = k - 1
        o = fast_eval.optimize(hf)
        kkt = kkt_q_sign("I", hf)
        kkt_fine = kkt_q_sign("I", hf, QB_R_FINE)
        out[f"{k:.4f}"] = dict(q=o["q"], q0=o["q0"], t=o["t"], L=o["L"],
                               kkt=kkt, kkt_fine=kkt_fine)
    return out


def switch_grid():
    out = {}
    for k in np.arange(1.755, 1.8001, 0.00125):
        hf = k - 1
        o = fast_eval.optimize(hf)
        E, meta = fast_eval.all_E(hf, o["t"], o["q0"], o["q"])
        act = [meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9]
        a11 = sorted({int(r[3]) for _, r in act if len(r) == 4})
        if a11 == [0]:
            regime = "I"
        elif set(a11) <= {1, 2, 3}:
            regime = "II"
        else:
            regime = "mixed"
        out[f"{k:.4f}"] = dict(q=o["q"], q0=o["q0"], t=o["t"], L=o["L"],
                               n_active=len(act), a11=a11, regime=regime)
    return out


def main():
    entry = entry_grid()
    switch = switch_grid()
    qs = sorted((float(k), v["q"]) for k, v in entry.items())
    left = [k for k, q in qs if q <= 1e-9]
    right = [k for k, q in qs if q > 1e-9]
    bracket = dict(left_last=left[-1] if left else None,
                   right_first=right[0] if right else None)
    for tag in ("kkt", "kkt_fine"):
        kk = sorted((float(k), v[tag]["sign"]) for k, v in entry.items())
        z = [k for k, s in kk if s == "zero"]
        p = [k for k, s in kk if s == "positive"]
        bracket[f"{tag}_zero_last"] = z[-1] if z else None
        bracket[f"{tag}_pos_first"] = p[0] if p else None

    here = os.path.dirname(os.path.abspath(__file__))
    json.dump({"entry": entry, "switch": switch, "entry_bracket": bracket},
              open(os.path.join(here, "switch_r11.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print("entry bracket:", bracket)
    for k, v in switch.items():
        print(f"κ={k}: {v['regime']} n={v['n_active']} a11={v['a11']} L={v['L']:.5f}")


if __name__ == "__main__":
    main()
