# -*- coding: utf-8 -*-
"""R11 探针（数值优化 + Fraction 精确复核）：双轨道 6 支撑先验族在条带右端点
h=h_q+1/30 能否调到 L/c ≥ ψ(h)。

族：轨道 A=(h,t,t) 三排列各权 w/3；轨道 B=(h,1/3,1/3) 三排列各权 (1−w)/3。
scipy 仅优化 (t,w) 定位候选；落点用 lower_bound_exact 精确枚举复核。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
R5 = os.path.normpath(os.path.join(HERE, '..', '..', 'round5'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
sys.path.insert(0, R5)
import certify_static as cs  # noqa: E402

HQ = sp.simplify((5 + sp.sqrt(105)) / 24)
HHI = float(HQ + sp.Rational(1, 30))
PSI_HHI = float(2 * HHI - 1 + HHI ** 2 * (1 - 2 * HHI) / 3 + 2 / 81)


def worlds_of(t, w, h):
    A = [(h, t, t), (t, h, t), (t, t, h)]
    B = [(h, 1 / 3, 1 / 3), (1 / 3, h, 1 / 3), (1 / 3, 1 / 3, h)]
    worlds = A + B
    wts = [w / 3] * 3 + [(1 - w) / 3] * 3
    return worlds, wts


def neg_Lc(x):
    t, w = x
    if not (0 <= t <= 1 and 0 <= w <= 1):
        return 1e9
    worlds, wts = worlds_of(t, w, HHI)
    if not all(cs.feasible_world(r) for r in worlds):
        return 1e9
    L, _ = cs.lower_bound_exact([[F(y) for y in r] for r in worlds],
                                [F(y) for y in wts])
    return -float(L / F(1, 5))


best = None
for seed in [(0.325, 0.6), (1 / 3, 1.0), (0.3, 0.3), (0.35, 0.8)]:
    r = minimize(neg_Lc, x0=seed, method='Nelder-Mead',
                 options=dict(xatol=1e-6, fatol=1e-8, maxiter=300))
    if best is None or r.fun < best.fun:
        best = r

t, w = best.x
worlds, wts = worlds_of(float(t), float(w), HHI)
L, info = cs.lower_bound_exact([[F(y).limit_denominator(1000) for y in r] for r in worlds],
                               [F(y).limit_denominator(1000) for y in wts])
Lc = float(L / F(1, 5))
print(f"h={HHI:.6f} ψ={PSI_HHI:.6f}")
print(f"opt t={t:.5f} w={w:.5f}  exact L/c={Lc:.6f}  diff={Lc-PSI_HHI:+.6f}")
print(f"design={info[0]} rule={info[1]}")
print("worlds:", [[str(F(y).limit_denominator(1000)) for y in r] for r in worlds])
print("weights:", [str(F(y).limit_denominator(1000)) for y in wts])
import json
json.dump(dict(h=str(HHI), h_f=HHI, psi=PSI_HHI, t=float(t), w=float(w),
               Lc=Lc, diff=Lc - PSI_HHI, design=list(map(str, info[0])),
               rule=list(map(str, info[1])),
               worlds=[[str(F(y).limit_denominator(1000)) for y in r] for r in worlds],
               weights=[str(F(y).limit_denominator(1000)) for y in wts]),
          open(os.path.join(HERE, 'probe_two_orbit.json'), 'w', encoding='utf-8'),
          indent=1, ensure_ascii=False, default=str)
