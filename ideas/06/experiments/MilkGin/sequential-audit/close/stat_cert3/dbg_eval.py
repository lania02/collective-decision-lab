# -*- coding: utf-8 -*-
import os, sys
from fractions import Fraction as F
import numpy as np
_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _ROOT); sys.path.insert(0, _HERE)
from poly3 import E_poly3
from exact_static import peval, grad

MA = F(36883, 10**6); NB = F(11963, 20000); WB = F(8037, 20000)
polys = [E_poly3(a, MA, NB, WB) for a in range(4)]
for r0 in [[0.06415893]*3, [0.29288859,0.29288859,0.86935691], [0.2,0.2,0.8]]:
    r = [F(x) for x in r0]
    print("r=", r0)
    for a, p in enumerate(polys):
        g = [peval(gg, r) for gg in grad(p)]
        print(f"  ch{a} E={float(peval(p,r)):.8f} grad={[float(x) for x in g]}")
