# -*- coding: utf-8 -*-
"""分解 plan_poly 在 (1,1,1) 的取值，定位 1.0/c 来源；对比 E_poly。"""
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys, exact_static as es

C = F(1, 5)
plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))
PAIRS = [(0,1,2),(0,2,1),(1,2,0)]

def acc(r):
    return [1-C*(r[0]+r[1]+r[2]),
            1-C+C*(r[0]-r[1]-r[2]), 1-C+C*(r[1]-r[0]-r[2]),
            1-C+C*(r[2]-r[0]-r[1])]

for k in ["1.7", "1.8"]:
    x = [F(v) for v in plans[k]["x"]]
    a,b,c,d,e,f,g,y,p,q = x
    r = (F(1),F(1),F(1))
    A = acc(r)
    print(f"=== kappa {k} x={[str(v) for v in x]}")
    print("  acc:", [float(v) for v in A])
    R = es.regret_poly(1)
    print("  R[1]-chamber acc/C:", [str(float(v/C)) for v in [es.peval(z, r) for z in R]])
    # per pair outcome
    for (i,j,k2) in PAIRS:
        xi=xj=F(1)
        p10=xi*(1-xj); p01=(1-xi)*xj; p11=xi*xj; p00=(1-xi)*(1-xj)
        w11={1+i:e/2,1+j:e/2,1+k2:f,0:g}
        def act(w): return sum((wt*es.peval(R[ai],r) for ai,wt in w.items()), F(0))
        print(f"  pair {i,j,k2} p11={p11} act11/C={float(act(w11)/C):.4f}")
    # E_poly 2-param corner
    Eu = es.E_poly(1, F(1,2), F(1,2))
    print("  E_poly(1,u=1/2,v=1/2) at (1,1,1)/C =", float(es.peval(Eu,r)/C))
