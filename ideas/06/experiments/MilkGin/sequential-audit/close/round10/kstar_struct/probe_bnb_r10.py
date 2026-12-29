# -*- coding: utf-8 -*-
"""R10 scratch（非证书）：先验窗内候选 ε0 的 B&B 边界扫描，只读复用 round9/tight_r9。

复用 round9 的 Fraction Bernstein B&B（扇区 + chamber B + 可行域剪枝）；
本轮不修改 round5–round9 任何文件。数值仅定位候选，证书入口为 check_r10_tight.py。
逐槽打印，避免单槽不闭合阻塞其余结果。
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

# (key, eps0, hmax 有理保守上界)
CASES = [
    ('1/40', F(1, 40), F(661, 1000)),
    ('1/36', F(1, 36), F(664, 1000)),
    ('1/35', F(1, 35), F(665, 1000)),
    ('1/34', F(1, 34), F(666, 1000)),
    ('1/33', F(1, 33), F(666, 1000)),
    ('1/32', F(1, 32), F(3333, 5000)),
]

c7 = sk.constants()
k1f = c7['kappa1f']; m0f = c7['m0f']
gpf = sp.lambdify(sk.h, sp.diff(2*sk.h - 1 + sk.h**2*(1-2*sk.h)/3, sk.h), 'numpy')


def run_case(eps, hmax, max_boxes=120_000):
    # D_U：全可行域
    cU, bU, wU = t9.bnb(sk.D_SYM, 0, hmax, F(1, 10), sector=False,
                        max_boxes=max_boxes)
    LM = F(0); boxesM = 0; closedM = True; worstM = None
    Luv = F(0); boxesuv = 0; closeduv = True; worstuv = None
    for k in range(3):
        cu, bu, wu = t9.bnb(Dp[k], k, hmax, F(3, 5), 1, sector=True,
                            max_boxes=max_boxes)
        cl, bl, wl = t9.bnb(Dp[k], k, hmax, F(3, 5), -1, sector=True,
                            max_boxes=max_boxes)
        LM = max(LM, wu, wl); boxesM += bu + bl; closedM &= cu and cl
        worstM = wu if worstM is None else max(worstM, wu, wl)
        for i in range(3):
            if i == k:
                continue
            cu, bu, wu = t9.bnb(Dp[i], k, hmax, F(27, 100), 1, sector=True,
                                max_boxes=max_boxes)
            cl, bl, wl = t9.bnb(Dp[i], k, hmax, F(27, 100), -1, sector=True,
                                max_boxes=max_boxes)
            Luv = max(Luv, wu, wl); boxesuv += bu + bl; closeduv &= cu and cl
    return dict(D=wU, D_f=float(wU), D_closed=bool(cU), D_boxes=bU,
                LM=LM, LM_f=float(LM), LM_closed=bool(closedM), LM_boxes=boxesM,
                Luv=Luv, Luv_f=float(Luv), Luv_closed=bool(closeduv),
                Luv_boxes=boxesuv)


for key, eps, hmax in CASES:
    cov = bool(sp.simplify(HQ + sp.Rational(eps) - HI) < 0)
    t0 = time.time()
    b = run_case(eps, hmax)
    dt = time.time() - t0
    Luvf = b['Luv_f']; LMf = b['LM_f']
    alpha = k1f / (9 * Luvf**2)
    cpr = k1f**2 / (18 * Luvf**2)
    mA = m0f - alpha * float(eps) * b['D_f']
    mB = float(gpf(float(hmax))) - alpha * float(eps) * LMf
    wmax = alpha * float(eps)
    print(f"\n=== ε0={key}  hmax={hmax} ({float(hmax):.5f})  prior_covered={cov}  {dt:.1f}s ===")
    print(f"  D_U={b['D']} closed={b['D_closed']} boxes={b['D_boxes']}")
    print(f"  L_M={b['LM']} ({LMf:.6f}) closed={b['LM_closed']} boxes={b['LM_boxes']}")
    print(f"  L_uv={b['Luv']} ({Luvf:.6f}) closed={b['Luv_closed']} boxes={b['Luv_boxes']}")
    print(f"  α*={alpha:.6f}  c_proof={cpr:.6f}  margin_A={mA:.6f}  margin_B={mB:.6f}  w_max={wmax:.4e}")
    print(f"  c_proof>0.1: {cpr > 0.1}  margins>0: {mA > 0 and mB > 0}  w<1: {wmax < 1}")
    sys.stdout.flush()
