# -*- coding: utf-8 -*-
"""R8 scratch：定位可行域 D 极值与梯度极值点。"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

HQ = float(sk.HQ)
hmax = HQ + 1 / 100
Df = sk.sp.lambdify(sk.R, sk.D_SYM, 'numpy')
Dpart = [sk.sp.lambdify(sk.R, sk.sp.diff(sk.D_SYM, ri), 'numpy') for ri in sk.R]

g = np.linspace(0, 1, 81)
Gx, Gy, Gz = np.meshgrid(g, g, g, indexing='ij')
P = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], -1)
r1, r2, r3 = P[:, 0], P[:, 1], P[:, 2]
dm = np.maximum.reduce([r1 + r2 - r3, r1 + r3 - r2, r2 + r3 - r1])
P = P[dm <= hmax + 1e-12]
v = Df(P[:, 0], P[:, 1], P[:, 2])

for label, idx in [('D min', np.argsort(v)[:5]), ('D max', np.argsort(-v)[:5])]:
    print(label)
    for i in idx:
        print(f"  r={np.round(P[i],4)} D={v[i]:.5f}")

for i, Di in enumerate(Dpart):
    vi = Di(P[:, 0], P[:, 1], P[:, 2])
    print(f"|D_{i+1}| 极值点:")
    for j in np.argsort(-np.abs(vi))[:5]:
        print(f"  r={np.round(P[j],4)} Di={vi[j]:.5f}")
