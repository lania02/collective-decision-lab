# -*- coding: utf-8 -*-
"""R10 探针：手写 LLL 复扫 V_acc/xA/t/s 低次关系（旁证），更新 vseq_r10.json 的 lll_scan。"""
import os, sys, json, time
import mpmath as mp
import sympy as sp
from fractions import Fraction as F

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

mp.mp.dps = 120
FUN = [sp.lambdify(SYMS, e, "mpmath") for e in EQ]
JF = [[sp.lambdify(SYMS, sp.diff(e, v), "mpmath") for v in SYMS] for e in EQ]
guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
for _ in range(20):
    fy = [mp.mpf(f(*y)) for f in FUN]
    if mp.norm(fy, 2) < mp.mpf("1e-100"): break
    A = mp.matrix([[mp.mpf(g(*y)) for g in row] for row in JF])
    dy = mp.lu_solve(A, mp.matrix([-v for v in fy]))
    y = [y[i] + dy[i] for i in range(6)]
hp = dict(zip(SYMS, y))
V_acc = mp.mpf(sp.N(E0A.subs(hp), 100))

def _lll(B, delta=F(99, 100)):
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
        if nrm[k] >= (delta-mu[k][k-1]**2)*nrm[k-1]: k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; Bs, mu, nrm = gs(); k = max(k-1, 1)
    return [[int(x) for x in row] for row in B]

def scan(x, dmax=8):
    scale = mp.mpf(10**40); out = []
    for d in range(1, dmax+1):
        rows = []
        for i in range(d+1):
            row = [0]*(d+1) + [int(mp.mpf(x**i)*scale)]
            row[i] = 1; rows.append(row)
        red = _lll(rows)
        best = min(red, key=lambda r: sum(z*z for z in r[:d+1]))
        c = [int(z) for z in best[:d+1]]
        res = sum(mp.mpf(ci)*(x**i) for i, ci in enumerate(c))
        bit = max((abs(z).bit_length() for z in c), default=0)
        out.append({"d": d, "resid": mp.nstr(abs(res), 4), "maxbit": bit})
    return out

res = {"V_acc": scan(V_acc), "xA": scan(hp[xA]), "t": scan(hp[t]), "s": scan(hp[s])}
for k, v in res.items():
    print(k, [(r["d"], r["resid"], r["maxbit"]) for r in v])

jp = os.path.join(_HERE, "vseq_r10.json")
j = json.load(open(jp, encoding="utf-8"))
j["lll_scan"] = res
json.dump(j, open(jp, "w", encoding="utf-8"), indent=1)
print("json patched")
