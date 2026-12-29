# -*- coding: utf-8 -*-
"""R9 scratch: chamber B (M>=1/2) 内各方向偏导极值（[数值]，非证书）。"""
import os, sys
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

HQ = float(sk.HQ)
Dp = [sp.lambdify(sk.R, sp.diff(sk.D_SYM, ri), 'numpy') for ri in sk.R]

for eps in (1/100, 1/50, 1/30):
    hmax = HQ + eps
    g = np.linspace(0, 1, 101)
    Gx, Gy, Gz = np.meshgrid(g, g, g, indexing='ij')
    P = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], -1)
    dm = np.maximum.reduce([P[:,0]+P[:,1]-P[:,2], P[:,0]+P[:,2]-P[:,1], P[:,1]+P[:,2]-P[:,0]])
    P = P[dm <= hmax + 1e-12]
    M = P.max(1)
    PB = P[M >= 1/2]
    print(f"\n=== eps={eps}, hmax={hmax:.5f}, chamber B n={len(PB)} ===")
    V = np.stack([Dp[i](PB[:,0], PB[:,1], PB[:,2]) for i in range(3)], 1)
    k = PB.argmax(1)
    rows = np.arange(len(PB))
    vM = V[rows, k]
    mask = np.ones_like(V, dtype=bool)
    mask[rows, k] = False
    vuv = V[mask]
    print(f" ∂_M: [{vM.min():+.5f}, {vM.max():+.5f}]")
    print(f" ∂_uv: [{vuv.min():+.5f}, {vuv.max():+.5f}]")
