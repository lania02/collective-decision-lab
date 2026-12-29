import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
import numpy as np
from fractions import Fraction as F
import sys, os
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "close", "stat_cert"))
from stat_cert import frac_inv3

H = [[F(-2794870579,10**10), F(-3785610889,10**11), F(-3785610889,10**11)],
     [F(-3785610889,10**11), F(-2794870579,10**10), F(-3785610889,10**11)],
     [F(-3785610889,10**11), F(-3785610889,10**11), F(-2794870579,10**10)]]
Y = frac_inv3(H)
Yn = np.linalg.inv(np.array([[float(v) for v in row] for row in H]))
print("Y frac:")
for row in Y: print("  ", [float(v) for v in row])
print("Y numpy:\n", Yn)
# YH = I?
YH = [[sum(Y[t][k]*H[k][u] for k in range(3)) for u in range(3)] for t in range(3)]
print("YH:")
for row in YH: print("  ", [float(v) for v in row])
