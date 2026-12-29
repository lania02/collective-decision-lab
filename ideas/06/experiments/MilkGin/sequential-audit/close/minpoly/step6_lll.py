# -*- coding: utf-8 -*-
"""LLL integer-relation scan for minpoly of u*, q*, V* at 1500 digits."""
import os
from decimal import Decimal, getcontext
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
getcontext().prec = 1500
vals = open(os.path.join(HERE, "hp1500.txt")).read().split()
U, Q, V = Decimal(vals[0]), Decimal(vals[1]), Decimal(vals[2])


def lll(B, delta=F(99, 100)):
    n = len(B)
    m = len(B[0])
    B = [[F(x) for x in row] for row in B]

    def gs():
        Bs = []
        mu = [[F(0)] * n for _ in range(n)]
        nrm = [F(0)] * n
        for i in range(n):
            v = B[i][:]
            for j in range(i):
                mu[i][j] = sum(B[i][k] * Bs[j][k] for k in range(m)) / nrm[j]
                v = [v[k] - mu[i][j] * Bs[j][k] for k in range(m)]
            Bs.append(v)
            nrm[i] = sum(x * x for x in v)
        return Bs, mu, nrm

    Bs, mu, nrm = gs()
    k = 1
    it = 0
    while k < n and it < 5000:
        it += 1
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > F(1, 2):
                num, den = mu[k][j].numerator, mu[k][j].denominator
                qv = (num + den // 2) // den if num >= 0 else -((-num + den // 2) // den)
                B[k] = [B[k][x] - qv * B[j][x] for x in range(m)]
                Bs, mu, nrm = gs()
        if nrm[k] >= (delta - mu[k][k - 1] ** 2) * nrm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bs, mu, nrm = gs()
            k = max(k - 1, 1)
    return [[int(x) for x in row] for row in B]


def scan(name, x, dmax=14):
    print(f"=== {name} ===")
    P = 1200
    scale = 10 ** P
    for d in range(1, dmax + 1):
        rows = []
        for i in range(d + 1):
            row = [0] * (d + 1) + [int((x ** i) * scale)]
            row[i] = 1
            rows.append(row)
        red = lll(rows)
        best = min(red, key=lambda r: sum(z * z for z in r[:d + 1]))
        c = best[:d + 1]
        res = sum(Decimal(ci) * (x ** i) for i, ci in enumerate(c))
        bit = max((abs(x).bit_length() for x in c), default=0)
        flag = "  <<<" if abs(res) < Decimal(10) ** (-100) else ""
        print(f"d={d:2d} max|c|~2^{bit} residual={res:.2E}{flag}")
        if flag:
            print("   relation:", c)


scan("q*", Q)
scan("u*", U)
scan("V*", V)
