# -*- coding: utf-8 -*-
"""R8：120 位高精度根上的 LLL 整数关系扫描（xA,t,s,V_F）。"""
import os, sys, time
import mpmath as mp
from fractions import Fraction as F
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

def f(y): return [mp.mpf(f(*y)) for f in FUN]

guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
for _ in range(10):
    fy = f(y)
    if mp.norm(fy, 2) < mp.mpf("1e-100"):
        break
    A = mp.matrix([[mp.mpf(g(*y)) for g in row] for row in JF])
    dy = mp.lu_solve(A, mp.matrix([-v for v in fy]))
    y = [y[i] + dy[i] for i in range(6)]

vals = dict(zip(SYMS, y))
V_acc = mp.mpf(sp.N(E0A.subs({k: v for k, v in vals.items()}), 100))
V_F = V_acc * 5
print("V_acc =", mp.nstr(V_acc, 25), " V_F =", mp.nstr(V_F, 25))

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

def scan(name, x, dmax=10):
    print(f"\n=== {name} ===")
    P = 90
    scale = 10**P
    for d in range(1, dmax+1):
        rows = []
        for i in range(d+1):
            row = [0]*(d+1) + [int(mp.mpf(x**i)*scale)]
            row[i] = 1; rows.append(row)
        red = lll(rows)
        best = min(red, key=lambda r: sum(z*z for z in r[:d+1]))
        c = best[:d+1]
        res = sum(mp.mpf(ci)*(x**i) for i, ci in enumerate(c))
        bit = max((abs(z).bit_length() for z in c), default=0)
        flag = "  <<<" if abs(res) < mp.mpf("1e-8") else ""
        print(f"d={d:2d} max|c|~2^{bit} residual={mp.nstr(abs(res),4)}{flag}")
        if flag:
            print("   relation:", c)

scan("xA", vals[xA])
scan("t", vals[t])
scan("s", vals[s])
scan("V_F", V_F)
