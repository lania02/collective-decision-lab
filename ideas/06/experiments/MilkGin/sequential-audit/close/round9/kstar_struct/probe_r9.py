# -*- coding: utf-8 -*-
"""R9 scratch：跑三个 ε0 证书界，打印叶子/盒数/耗时（非交付入口）。"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import tight_r9 as t9  # noqa: E402

HQ = t9.sk.HQ
CASES = [
    ('1/100', F(6453, 10000), F(53, 100), F(13, 50)),
    ('1/50', F(1311, 2000), F(11, 20), F(27, 100)),
    ('1/30', F(1338, 2000), F(57, 100), F(27, 100)),
]

for name, hmax, tlm, tuv in CASES:
    # 核验 hmax ≥ h_q + ε0（精确根式）
    eps = F(name)
    lhs = sp.simplify(HQ + eps)
    ok = sp.simplify(sp.Rational(hmax) - lhs)
    vert = (4 * hmax - 1) / 3
    print(f"\n=== ε0={name} hmax={hmax} ({float(hmax)}) 顶点梯度下界={float(vert):.5f} ≥0:",
          bool(sp.simplify(sp.Rational(hmax) - lhs) >= 0), flush=True)
    res = t9.feasible_bounds(hmax, target_LM=tlm, target_Luv=tuv)
    print(f"  D_U={res['D_upper']}≈{res['D_upper_f']:.6f} closed={res['D_closed']} boxes={res['D_boxes']}", flush=True)
    print(f"  L_M={res['L_M']}≈{res['L_M_f']:.6f} closed={res['L_M_closed']} boxes={res['L_M_boxes']}", flush=True)
    print(f"  L_uv={res['L_uv']}≈{res['L_uv_f']:.6f} closed={res['L_uv_closed']} boxes={res['L_uv_boxes']}", flush=True)
    k1 = sp.simplify(-sp.diff(t9.sk.G_SYM, t9.sk.h).subs(t9.sk.h, HQ))
    k1f = float(k1)
    Luv = res['L_uv_f']
    alpha = k1f / (9 * Luv ** 2)
    cpr = k1f ** 2 / (18 * Luv ** 2)
    print(f"  α*={alpha:.6f} c_proof={cpr:.6f}", flush=True)
