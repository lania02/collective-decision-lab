# -*- coding: utf-8 -*-
"""R11 公共模块：只读复用 R9 r9_common（计划构造、F 单位多项式、ψ、求值/梯度/Hessian）。

口径不变（MODEL.md）：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；
F 单位悔损 R_a=d_a−min_b d_b；h=κ−1；D(κ)={max_i d_i≤κ}。
路径全部 __file__ 相对定位；不修改 round5–round10 任何文件。
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R9_STATIC = os.path.join(EXP, "close", "round9", "static_window")
sys.path.insert(0, R9_STATIC)

import r9_common as _R9  # noqa: E402

psi_of = _R9.psi_of
build_designs = _R9.build_designs
polys_f = _R9.polys_f
peval = _R9.peval
numeric_sup = _R9.numeric_sup
CHAM = _R9.CHAM
C5 = _R9.C5
PAIRS = _R9.PAIRS
PAIR_RULE = _R9.PAIR_RULE
