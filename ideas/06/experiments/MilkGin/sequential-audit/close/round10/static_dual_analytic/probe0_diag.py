# -*- coding: utf-8 -*-
"""R10 探查 0：诊断 h=0.70 失败根因 + 过渡段数值行为（float，非证书）。"""
import os, sys
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV  # noqa: E402

GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}


def fast(hf):
    o = fast_eval.optimize(hf)
    E, meta = fast_eval.all_E(hf, o["t"], o["q0"], o["q"])
    act = [meta[i] for i in np.where(E <= E.min() + 1e-9)[0]]
    a11 = sorted({int(r[3]) for _, r in act if len(r) == 4})
    print(f"  fast_eval: t={o['t']:.5f} q0={o['q0']:.5f} q={o['q']:.5f} L={o['L']:.5f} "
          f"nactive={len(act)} a11={a11}")
    for m, v in sorted(zip(act, E[E <= E.min() + 1e-9]))[:8]:
        print(f"    act {m} E={v:.5f}")


def kkt(regime, hf):
    xf, cost, fun = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    J = kkt_mu.j_num(regime, xf, hf)
    cond = np.linalg.cond(J)
    print(f"  KKT [{regime}]: x={np.round(xf, 5)} cost={cost:.3e} cond={cond:.1f} fun={np.round(fun, 4)}")
    return xf


for hf in [0.70, 0.72, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.80, 0.81, 0.82]:
    print(f"\n=== h={hf} ===")
    fast(hf)
    kkt("I", hf)
    kkt("II", hf)
