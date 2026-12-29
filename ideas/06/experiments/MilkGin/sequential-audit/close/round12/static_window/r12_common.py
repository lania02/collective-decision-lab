# -*- coding: utf-8 -*-
"""R12 公共模块：只读复用 R11 r11_common（计划构造、F 单位多项式、ψ、求值/梯度/Hessian）。

口径不变（MODEL.md）：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；
F 单位悔损 R_a=d_a−min_b d_b；h=κ−1；D(κ)={max_i d_i≤κ}。
路径全部 __file__ 相对定位；不修改 round5–round11 任何文件。
"""
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R11_STATIC = os.path.join(EXP, "close", "round11", "static_window")
sys.path.insert(0, R11_STATIC)

import r11_common as _R11  # noqa: E402

psi_of = _R11.psi_of
build_designs = _R11.build_designs
polys_f = _R11.polys_f
peval = _R11.peval
numeric_sup = _R11.numeric_sup
CHAM = _R11.CHAM
C5 = _R11.C5
PAIRS = _R11.PAIRS
PAIR_RULE = _R11.PAIR_RULE
