# -*- coding: utf-8 -*-
import json, os, time
from modpoly import mmod, mgcd, msub, mpow, trim

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]
p = 65521
f = mmod(R1, p)
print("deg", len(f) - 1)
cur = [0, 1]
for k in range(1, 19):
    t0 = time.time()
    cur = mpow(cur, p, p)
    t1 = time.time()
    g = mgcd(f, msub(cur, [0, 1], p), p)
    t2 = time.time()
    print(f"k={k} curdeg={len(cur)-1} pow={t1-t0:.3f} gcd={t2-t1:.3f} gdeg={len(g)-1}")
