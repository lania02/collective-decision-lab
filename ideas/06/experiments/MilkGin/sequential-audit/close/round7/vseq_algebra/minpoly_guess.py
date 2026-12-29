# -*- coding: utf-8 -*-
"""R7：高精密数值解 + LLL 整数关系扫描，猜测 V_seq(2) 的极小多项式次数。

[数值] 非证书：根由 KKT 方程组数值求解得到；LLL 残差仅作代数结构线索。
"""
import os, sys, time
from fractions import Fraction as F
import sympy as sp
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, EQ, SYMS)

# 1) sympy 高精密数值解
guess = {xA: 0.064194, t: 0.292831, s: 0.869318, m: 0.036679, n: 0.598164, lam: 0.11337}
t0 = time.time()
sol = sp.nsolve(EQ, SYMS, [guess[v] for v in SYMS], tol=1e-30, maxsteps=200)
print("nsolve:", [str(v) for v in sol], "elapsed", round(time.time()-t0, 1), "s")
sub = dict(zip(SYMS, sol))
V_acc = sp.N(E0A.subs(sub), 60)
V_F = V_acc / sp.Rational(1, 5)
print("V* acc =", V_acc)
print("V* F   =", V_F)

# 2) LLL 扫描（复用 minpoly step6 的手写 LLL）
def lll(B, delta=F(99, 100)):
    n = len(B); m = len(B[0])
    B = [[F(x) for x in row] for row in B]
    def gs():
        Bs = []; mu = [[F(0)]*n for _ in range(n)]; nrm = [F(0)]*n
        for i in range(n):
            v = B[i][:]
            for j in range(i):
                mu[i][j] = sum(B[i][k]*Bs[j][k] for k in range(m))/nrm[j]
                v = [v[k]-mu[i][j]*Bs[j][k] for k in range(m)]
            Bs.append(v); nrm[i] = sum(x*x for x in v)
        return Bs, mu, nrm
    Bs, mu, nrm = gs(); k = 1; it = 0
    while k < n and it < 5000:
        it += 1
        for j in range(k-1, -1, -1):
            if abs(mu[k][j]) > F(1, 2):
                num, den = mu[k][j].numerator, mu[k][j].denominator
                qv = (num+den//2)//den if num >= 0 else -((-num+den//2)//den)
                B[k] = [B[k][x]-qv*B[j][x] for x in range(m)]
                Bs, mu, nrm = gs()
        if nrm[k] >= (delta-mu[k][k-1]**2)*nrm[k-1]:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; Bs, mu, nrm = gs(); k = max(k-1, 1)
    return [[int(x) for x in row] for row in B]


v = float(V_F)
P = 60
scale = 10**P
print("\n=== LLL scan V* (F unit), v=%.12f ===" % v)
for d in range(1, 13):
    rows = []
    for i in range(d+1):
        row = [0]*(d+1) + [int(round(v**i*scale))]
        row[i] = 1; rows.append(row)
    red = lll(rows)
    best = min(red, key=lambda r: sum(z*z for z in r[:d+1]))
    c = best[:d+1]
    res = sum(ci*v**i for i, ci in enumerate(c))
    bit = max((abs(x).bit_length() for x in c), default=0)
    flag = "  <<<" if abs(res) < 10**(-8) else ""
    print(f"d={d:2d} max|c|~2^{bit} residual={res:.3e}{flag} coeffs={c}")
