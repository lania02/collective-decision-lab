# -*- coding: utf-8 -*-
import json, os, time
from decimal import Decimal, getcontext
from modpoly import mmod, mgcd, mderiv, distinct_degree, trim

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]
print("deg R1:", len(R1) - 1)

for p in (65521, 65519, 32749):
    t0 = time.time()
    Rm = mmod(R1, p)
    d = mderiv(Rm, p)
    g = mgcd(Rm, d, p)
    print(f"p={p}: gcd degree={len(g)-1} squarefree={g==[1]} time={time.time()-t0:.2f}s")
    t0 = time.time()
    sdf = distinct_degree(Rm, p)
    print("  DD:", [(k, len(x) - 1) for k, x in sdf], f"time={time.time()-t0:.2f}s")

getcontext().prec = 420
vals = open(os.path.join(HERE, "..", "..", "hp_values.txt")).read().split()
qstar = Decimal(vals[1])
s = Decimal(0)
for c in reversed(R1):
    s = s * qstar + Decimal(c)
print("R1(q*) ~", f"{s:.3E}")
