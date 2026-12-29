# -*- coding: utf-8 -*-
"""static_window 公共口径与枚举（复用 round5 平台终点脚本，不改动它们）。

口径（MODEL.md）：c=1/5；d_0=r1+r2+r3，d_i=1−r_i+r_j+r_l；
acc_MAJ=1−c·d_0，acc_i=1−c·d_i；悔损 R=max_b acc_b−acc_a；
D(κ)={max_i d_i≤κ}，h=κ−1；F 单位=acc/c。
ψ(h)=2h−1+h²(1−2h)/3+2/81（F 单位）。
"""
import os, sys, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
R5PE = os.path.normpath(os.path.join(HERE, "..", "..", "round5", "platform_end"))
R5 = os.path.normpath(os.path.join(HERE, "..", "..", "round5"))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, R5PE)
sys.path.insert(0, R5)
sys.path.insert(0, ROOT)

import platform_common as pc  # noqa: E402
from block1_orbit import static_strategy_E, DESIGNS  # noqa: E402

# ψ(h) = 2h−1 + h²(1−2h)/3 + 2/81，多项式 (c0,c1,c2,c3)
PSI_POLY = (F(-79, 81), F(2), F(1, 3), F(-2, 3))


def psi_val(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def enumerate_static():
    """960 条纯静态策略。返回 list of dict：
    design, rule, E_prior(h) 三次多项式（先验 λ_h 期望悔损，F 单位）。
    """
    out = []
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        for rule in itertools.product(range(4), repeat=n_out):
            E = static_strategy_E(d, rule)
            E4 = list(E) + [F(0)] * (4 - len(E))
            out.append({"design": d, "rule": tuple(rule), "E": tuple(E4)})
    return out


def gap_poly(s):
    """gap'(h)=E_s(h)−ψ(h)，F 单位。"""
    E = s["E"]
    return pc.poly_trim(tuple(E[i] - PSI_POLY[i] for i in range(4)))
