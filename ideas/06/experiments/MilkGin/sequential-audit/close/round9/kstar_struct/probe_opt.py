# -*- coding: utf-8 -*-
"""R9 scratch: SLSQP 求 sector 内偏导真极值（[数值]）。"""
import os, sys
import numpy as np
import sympy as sp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
sys.path.insert(0, R7)
import skeleton as sk  # noqa: E402

HQ = float(sk.HQ)
Dp = [sp.lambdify(sk.R, sp.diff(sk.D_SYM, sk.R[i]), 'numpy') for i in range(3)]

for eps in (1/100, 1/50, 1/30):
    hmax = HQ + eps
    print(f"\n=== eps={eps:.4f} hmax={hmax:.5f} ===")
    def feas_cons():
        cs = []
        for i in range(3):
            o = [j for j in range(3) if j != i]
            cs.append({'type': 'ineq', 'fun': lambda x, o=o: hmax - (x[o[0]]+x[o[1]]-x[i])})
        return cs
    for k in range(3):
        o = [j for j in range(3) if j != k]
        sec = [{'type': 'ineq', 'fun': lambda x, o=o: x[k]-x[o[0]]},
               {'type': 'ineq', 'fun': lambda x, o=o: x[k]-x[o[1]]},
               {'type': 'ineq', 'fun': lambda x: x[k]-0.5}]
        for i in range(3):
            f = lambda x: -Dp[i](x[0], x[1], x[2])
            best = None
            for x0 in ([.3,.3,.3],[.6,.2,.2],[.1,.1,.6],[.2,.6,.2],[.5,.1,.1],[0,0,.6],[.1,.5,.1]):
                r = minimize(f, x0, method='SLSQP', bounds=[(0,1)]*3,
                             constraints=feas_cons()+sec, options=dict(ftol=1e-14, maxiter=300))
                if r.success and (best is None or -r.fun > best):
                    best = -r.fun; pt = r.x
            slot = 'M' if i == k else 'uv'
            print(f"  S{k} D{i} [{slot}] sup={best:.5f} @ {np.round(pt,4)}")
