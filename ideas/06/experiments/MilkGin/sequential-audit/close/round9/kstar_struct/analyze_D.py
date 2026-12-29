# -*- coding: utf-8 -*-
"""R9 scratch: 展开 D_SYM、偏导、二阶导，定位可行域梯度极值（[数值]，非证书）。"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

R = sk.R
D = sk.D_SYM
print("D =", sp.expand(D))
for i, ri in enumerate(R):
    Di = sp.diff(D, ri)
    print(f"\nD_{i+1} =", sp.expand(Di))
for i, ri in enumerate(R):
    for j, rj in enumerate(R):
        if j >= i:
            Dij = sp.diff(D, ri, rj)
            print(f"D_{i+1}{j+1} =", sp.expand(Dij))

# 二阶导矩阵是常数（三次多项式）
H = sp.Matrix([[sp.diff(D, R[i], R[j]) for j in range(3)] for i in range(3)])
print("\nHessian:\n", sp.simplify(H))

# 数值：可行域网格扫梯度极值
import numpy as np
HQ = float(sk.HQ)
for eps in (1/100, 1/50, 1/30):
    hmax = HQ + eps
    Df = sp.lambdify(R, D, 'numpy')
    Dp = [sp.lambdify(R, sp.diff(D, ri), 'numpy') for ri in R]
    g = np.linspace(0, 1, 121)
    Gx, Gy, Gz = np.meshgrid(g, g, g, indexing='ij')
    P = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], -1)
    dm = np.maximum.reduce([P[:,0]+P[:,1]-P[:,2], P[:,0]+P[:,2]-P[:,1], P[:,1]+P[:,2]-P[:,0]])
    P = P[dm <= hmax + 1e-12]
    print(f"\n=== eps={eps}, hmax={hmax:.5f}, n={len(P)} ===")
    for i, Di in enumerate(Dp):
        vi = Di(P[:,0], P[:,1], P[:,2])
        jx = np.argmax(vi); jn = np.argmin(vi)
        print(f" D_{i+1}: max={vi[jx]:+.5f} @ {np.round(P[jx],4)}; min={vi[jn]:+.5f} @ {np.round(P[jn],4)}")
    v = Df(P[:,0], P[:,1], P[:,2])
    print(f" D: max={v.max():.5f}, min={v.min():.5f}")
