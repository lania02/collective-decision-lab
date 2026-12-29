# -*- coding: utf-8 -*-
import os, sys, json
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys, exact_static as es

plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))
x = plans["1.7"]["x"]
Pol = [polys.plan_poly(am, x) for am in range(4)]
print("E_poly(1) keys/coeffs:")
for k, v in sorted(Pol[1].items()):
    print(" ", k, v, "=", float(v))

corners = [(1,0,0),(1,1,0),(1,0,1),(0,0,0),(0,1,1),(1,1,1),
           (F(1,2),0,0),(F(1,2),F(1,2),0),(0.7,0.266,0.266)]
for r in corners:
    rf = [F(v) if not isinstance(v, F) else v for v in r]
    v0 = polys.evaluate(Pol[0], rf); v1 = polys.evaluate(Pol[1], rf)
    acc = [es.peval(es.ACC[a], rf) for a in range(4)]
    print(f"r={tuple(round(float(z),3) for z in rf)} MAJpoly/c={float(v0)/0.2:.4f} "
          f"J1poly/c={float(v1)/0.2:.4f} acc={[round(float(a),3) for a in acc]}")
