# -*- coding: utf-8 -*-
import json, os, time
from fractions import Fraction as F
from polycore import build, deg_u
from modpoly import mmod, mgcd, mderiv, mdivmod, trim, mmul

HERE = os.path.dirname(os.path.abspath(__file__))
A, B, P, Qpoly, g, Fu, w = build()

def coeff_u(f, i):
    return {j: v for (ii, j), v in f.items() if ii == i}

for name, f, du in (("P", P, deg_u(P)), ("Q", Qpoly, deg_u(Qpoly))):
    for i in range(du, -1, -1):
        c = coeff_u(f, i)
        if c:
            polyq = [0] * (max(c) + 1)
            for j, v in c.items():
                polyq[j] = v
            print(f"{name} u^{i} q-poly:", [str(x) for x in polyq])
    print()

R = json.load(open(os.path.join(HERE, "R_q.json")))["coeffs_low_to_high"]

for p in (65521, 65519, 32749, 100003):
    t0 = time.time()
    Rm = mmod(R, p)
    d = mderiv(Rm, p)
    g = mgcd(Rm, d, p)
    print(f"p={p}: gcd degree={len(g)-1}  time={time.time()-t0:.2f}s")
