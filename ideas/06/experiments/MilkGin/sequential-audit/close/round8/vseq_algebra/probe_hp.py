# -*- coding: utf-8 -*-
"""R8 探测：KKT 高精密根（mpmath Newton），记录残差与可达精度。"""
import os, sys, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

mp.mp.dps = 120
FUN = [sp.lambdify(SYMS, e, "mpmath") for e in EQ]
JAC = [[sp.diff(e, v) for v in SYMS] for e in EQ]
JF = [[sp.lambdify(SYMS, e, "mpmath") for e in row] for row in JAC]

def f(y):
    return [mp.mpf(f(*y)) for f in FUN]

def jac(y):
    return [[mp.mpf(g(*y)) for g in row] for row in JF]

guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
t0 = time.time()
for it in range(40):
    fy = f(y)
    nrm = mp.norm(fy, 2)
    print(f"it {it:2d} resid={mp.nstr(nrm, 6)}")
    if nrm < mp.mpf("1e-100"):
        break
    J = jac(y)
    A = mp.matrix(J); b = mp.matrix([-v for v in fy])
    dy = mp.lu_solve(A, b)
    y = [y[i] + dy[i] for i in range(6)]

sub = dict(zip(SYMS, y))
V_acc = mp.mpf(sp.N(E0A.subs(sub), 100))
V_F = V_acc / mp.mpf(5)
print("\nsol:")
for v, val in zip(SYMS, y):
    print(f"  {v.name} = {mp.nstr(val, 30)}")
print("V_acc =", mp.nstr(V_acc, 30))
print("V_F   =", mp.nstr(V_F, 30))
print("elapsed", round(time.time() - t0, 1), "s")
