# -*- coding: utf-8 -*-
"""全盒网格扫 Pol[1] 找 1.0/c 来源；角点求值；最大系数。"""
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys

C = F(1, 5)
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))


def corners():
    return [(F(i), F(j), F(k)) for i in (0,1) for j in (0,1) for k in (0,1)]


for k in ["1.7"]:
    x = [F(v) for v in plans[k]["x"]]
    Pol = {am: polys.plan_poly(am, x) for am in range(4)}
    print("=== kappa", k, "x=", x)
    for am in range(4):
        print(f"--- Pol[{am}] coefficients (v/C, key)")
        for key, v in sorted(Pol[am].items(), key=lambda kv: -abs(kv[1]))[:6]:
            print(f"    {float(v/C):+.4f}  {key}")
    # corners
    for am in (0,1):
        print(f"--- Pol[{am}] corner values/C")
        for r in corners():
            v = polys.evaluate(Pol[am], r)
            if abs(v) > C*F(1,100):
                print(f"    {r}  v/C={float(v/C):+.4f}")
    # dense grid max of Pol[1]
    best = F(0); br = None
    N = 20
    for i in range(N+1):
        for j in range(N+1):
            for l in range(N+1):
                r = (F(i,N),F(j,N),F(l,N))
                v = polys.evaluate(Pol[1], r)
                if v > best: best, br = v, r
    print(f"Pol[1] grid max/C={float(best/C):.5f} at {br}")
