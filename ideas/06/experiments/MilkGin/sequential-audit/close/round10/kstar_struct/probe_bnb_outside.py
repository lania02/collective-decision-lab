# -*- coding: utf-8 -*-
"""R10 scratch（非证书）：窗外 ε0 与更紧 M 槽目标的 B&B 边界补测。

只读复用 round9/tight_r9；不修改 round5–round9。用于障碍表与边界定位。
"""
import os, sys, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R9 = os.path.normpath(os.path.join(HERE, '..', '..', 'round9', 'kstar_struct'))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
for p in (R9, R7, os.path.join(ROOT, 'seq'), HERE):
    sys.path.insert(0, p)

import skeleton as sk  # noqa: E402
import tight_r9 as t9  # noqa: E402

HQ = sk.HQ
HI = sp.Rational(2, 3)
Dp = [sp.diff(sk.D_SYM, sk.R[i]) for i in range(3)]

# (key, eps0, hmax, LM target)
CASES = [
    ('1/32', F(1, 32), F(3333, 5000), F(57, 100)),
    ('1/31', F(1, 31), F(668, 1000), F(57, 100)),
    ('1/30', F(1, 30), F(669, 1000), F(57, 100)),
    ('1/25', F(1, 25), F(676, 1000), F(57, 100)),
    ('1/20', F(1, 20), F(686, 1000), F(57, 100)),
]

c7 = sk.constants()
k1f = c7['kappa1f']; m0f = c7['m0f']
gpf = sp.lambdify(sk.h, sp.diff(2*sk.h - 1 + sk.h**2*(1-2*sk.h)/3, sk.h), 'numpy')
MB = 120_000

for key, eps, hmax, tLM in CASES:
    cov = bool(sp.simplify(HQ + sp.Rational(eps) - HI) < 0)
    t0 = time.time()
    cU, bU, wU = t9.bnb(sk.D_SYM, 0, hmax, F(1, 10), sector=False, max_boxes=MB)
    LM = F(0); boxesM = 0; closedM = True
    for k in range(3):
        cu, bu, wu = t9.bnb(Dp[k], k, hmax, tLM, 1, sector=True, max_boxes=MB)
        cl, bl, wl = t9.bnb(Dp[k], k, hmax, tLM, -1, sector=True, max_boxes=MB)
        LM = max(LM, wu, wl); boxesM += bu + bl; closedM &= cu and cl
    Luv = F(0); boxesuv = 0; closeduv = True
    for k in range(3):
        for i in range(3):
            if i == k:
                continue
            cu, bu, wu = t9.bnb(Dp[i], k, hmax, F(27, 100), 1, sector=True, max_boxes=MB)
            cl, bl, wl = t9.bnb(Dp[i], k, hmax, F(27, 100), -1, sector=True, max_boxes=MB)
            Luv = max(Luv, wu, wl); boxesuv += bu + bl; closeduv &= cu and cl
    dt = time.time() - t0
    Luvf = float(Luv); LMf = float(LM)
    alpha = k1f / (9 * Luvf**2); cpr = k1f**2 / (18 * Luvf**2)
    mA = m0f - alpha * float(eps) * float(wU)
    mB = float(gpf(float(hmax))) - alpha * float(eps) * LMf
    print(f"\n=== ε0={key} hmax={hmax} ({float(hmax):.5f}) covered={cov} {dt:.1f}s ===")
    print(f"  D_U={wU} closed={cU} boxes={bU}")
    print(f"  L_M={LM} ({LMf:.6f}) closed={closedM} boxes={boxesM}")
    print(f"  L_uv={Luv} ({Luvf:.6f}) closed={closeduv} boxes={boxesuv}")
    print(f"  c_proof={cpr:.6f} margin_A={mA:.6f} margin_B={mB:.6f} w_max={alpha*float(eps):.4e}")
    sys.stdout.flush()
