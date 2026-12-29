# -*- coding: utf-8 -*-
"""1.8/1.7 计划：Pol 各 chamber 在 8 角点 + D 内网格真实最大值。"""
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys

C = F(1, 5)
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))


def feas(r, h):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if r[j] + r[l] - r[i] > h: return False
    return True


for k in ["1.7", "1.8"]:
    x = [F(v) for v in plans[k]["x"]]
    h = F(plans[k]["h"])
    Pol = {am: polys.plan_poly(am, x) for am in range(4)}
    print(f"=== {k} h={float(h)}")
    for am in (0, 1):
        corn = [(r, polys.evaluate(Pol[am], r)) for r in
                [(F(i),F(j),F(l)) for i in (0,1) for j in (0,1) for l in (0,1)]]
        corn.sort(key=lambda t: -t[1])
        top = [(str(tuple(int(z) for z in r)), round(float(v/C),4), feas(r,h)) for r,v in corn[:3]]
        print(f"  Pol[{am}] top corners (r, v/C, Dfeasible): {top}")
    # D-restricted grid true max per chamber
    N = 24
    for am, reg in ((0, lambda r: r[0] <= F(1,2)), (1, lambda r: r[0] >= F(1,2))):
        best = F(-9); br = None
        for i in range(N+1):
            for j in range(N+1):
                for l in range(N+1):
                    r=(F(i,N),F(j,N),F(l,N))
                    if not feas(r,h) or not reg(r): continue
                    v=polys.evaluate(Pol[am], r)
                    if v>best: best,br=v,r
        print(f"  Pol[{am}] D-grid max/C={float(best/C):.5f} at {tuple(round(float(z),3) for z in br)}")
