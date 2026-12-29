# -*- coding: utf-8 -*-
"""逐 chamber 多项式：D 盒上网格最大 vs Bernstein 根盒上界，定位包络松来源。"""
import os, sys, json
import numpy as np
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "seq"))
import polys, exact_static as es, seq_ub as ub

plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))

def gen(h, N=26):
    g = np.linspace(0, 1, N+1); pts=[]
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        for a in g:
            for b in g:
                c = a+b-h
                if -1e-12 <= c <= 1+1e-12:
                    r=[0,0,0]; r[j]=a; r[l]=b; r[i]=c
                    if np.all(np.array(r)>=0) and np.all(np.array(r)<=1) and \
                       max(1-r[0]+r[1]+r[2],1-r[1]+r[0]+r[2],1-r[2]+r[0]+r[1])<=1+h+1e-9:
                        pts.append(r)
    return np.array(pts)

root = ((F(0),F(0),F(0)),(F(1),F(1),F(1)))
for k in ["1.7","1.75","1.8"]:
    x = plans[k]["x"]; h = float(plans[k]["h"]); G = gen(h)
    Pol = [polys.plan_poly(am, x) for am in range(4)]
    Ts = [ub.to_tensor(p) for p in Pol]
    print(f"κ={k} ψ={plans[k]['psi']:.6f}")
    for am in range(4):
        gm = max(float(polys.evaluate(Pol[am], r)) for r in G)
        bb = ub.bern_on_box(Ts[am], *root)
        print(f"  am={am} gridmax/c={gm/0.2:.6f}  rootBern/c={float(bb)/0.2:.6f}")
