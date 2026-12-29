# -*- coding: utf-8 -*-
"""对比 2-param E_poly(参考) 与一般 plan_poly 在 D 内网格上的真实最大值。"""
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys, exact_static as es

C = F(1, 5)
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))


def feas(r, h):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if r[j] + r[l] - r[i] > h: return False
    return True


def grid_max(P, h, reg, N=24):
    best = F(-9); br = None
    for i in range(N+1):
        for j in range(N+1):
            for l in range(N+1):
                r = (F(i, N), F(j, N), F(l, N))
                if not feas(r, h) or not reg(r): continue
                v = es.peval(P, r)
                if v > best: best, br = v, r
    return best, br


for k in ["1.7", "1.8"]:
    x = [F(v) for v in plans[k]["x"]]
    h = F(plans[k]["h"])
    e, q = x[4], x[9]
    u = F(1, 2) if e == 1 else None
    print(f"=== {k} h={float(h)} e={e} q(MAJ 00)={float(q)}")
    Pol = {am: polys.plan_poly(am, x) for am in range(4)}
    for am, reg in ((0, lambda r: r[0] <= F(1,2)), (1, lambda r: r[0] >= F(1,2))):
        bP, rP = grid_max(Pol[am], h, reg)
        line = f"  general Pol[{am}] Dgrid/C={float(bP/C):.5f} at {tuple(round(float(z),3) for z in rP)}"
        if u is not None:
            Pe = es.E_poly(am, u, q)
            bE, rE = grid_max(Pe, h, reg)
            line += f"  | E_poly[{am}] Dgrid/C={float(bE/C):.5f} at {tuple(round(float(z),3) for z in rE)}"
        print(line)
