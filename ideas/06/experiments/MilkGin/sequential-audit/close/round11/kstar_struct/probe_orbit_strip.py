# -*- coding: utf-8 -*-
"""R11 探针（[数值]，不进证明链）：轨道先验 960 条静态策略 gap'=E_s−ψ 在
条带 [2/3, h_q+1/30] 上的 declines 形状定位。

复用 round6/static_window/common.py 枚举（只读）；float 仅定位候选。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
R6 = os.path.normpath(os.path.join(HERE, '..', '..', 'round6', 'static_window'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R6)

import common as cw  # noqa: E402

HQ = (5 + __import__('sympy').sqrt(105)) / 24
H_STRIP_LO = 2 / 3
H_STRIP_HI = float(HQ + F(1, 30))
print(f"strip h in [{H_STRIP_LO:.6f}, {H_STRIP_HI:.6f}]  delta_max={H_STRIP_HI-2/3:.6f}")

strats = cw.enumerate_static()
gaps = [cw.gap_poly(s) for s in strats]


def ev(p, h):
    return sum(float(c) * h ** i for i, c in enumerate(p))


for h in (H_STRIP_LO, 0.667, H_STRIP_HI):
    vals = sorted((ev(g, h), i, g) for i, g in enumerate(gaps))
    print(f"\nh={h:.6f}  min gap'={vals[0][0]:+.6f}  次小={vals[1][0]:+.6f}  第三={vals[2][0]:+.6f}")
    for v, i, g in vals[:5]:
        print('   ', f"gap'={v:+.6f}", 'poly=', tuple(str(x) for x in g),
              'design=', strats[i]['design'], 'rule=', strats[i]['rule'])

# 负多项式在 2/3 处的一阶/二阶导数（判断线性还是二次跌落）
print("\n-- 条带内为负的多项式（端点 H_STRIP_HI 处值 < 0）--")
import sympy as sp
hs = sp.symbols('h')
neg = []
for i, g in enumerate(gaps):
    v = ev(g, H_STRIP_HI)
    if v < -1e-9:
        expr = sum(sp.Rational(str(c)) * hs ** k for k, c in enumerate(g))
        gp = sp.diff(expr, hs); gpp = sp.diff(gp, hs)
        g23 = expr.subs(hs, sp.Rational(2, 3))
        sl = gp.subs(hs, sp.Rational(2, 3))
        cu = gpp.subs(hs, sp.Rational(2, 3))
        neg.append((v, i, g, sp.simplify(g23), sp.simplify(sl), sp.simplify(cu)))
for v, i, g, g23, sl, cu in sorted(neg):
    print(f"  i={i} gap'(hi)={v:+.6f}  gap'(2/3)={g23}  g'(2/3)={sl}  g''(2/3)={cu}  poly={tuple(str(x) for x in g)}")
print(f"\nnegative count = {len(neg)} / {len(gaps)}")
