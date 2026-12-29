# -*- coding: utf-8 -*-
"""校验：解析悔损 vs action_regret；Fraction 归纳 vs float 归纳。"""
import os, sys, itertools
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))
from probe_lp2 import make_worlds, action_regret
from seq_core import regret_vec, backward_induction, float_induction, Fraction

R = make_worlds(0.05, 0.6)
reg_lp = action_regret(R, 0.2, 'global4')
maxerr = 0.0
for i, r in enumerate(R):
    rv = regret_vec(r)
    err = max(abs(rv[a] - reg_lp[i, a]) for a in range(4))
    maxerr = max(maxerr, err)
print("regret simplification max abs err vs LP:", maxerr)

# 取一组有理世界 + 权重，比较 Fraction 与 float 归纳
worlds = [(Fraction(3, 10), Fraction(7, 8), Fraction(3, 10)),
          (Fraction(7, 8), Fraction(3, 10), Fraction(3, 10)),
          (Fraction(3, 10), Fraction(3, 10), Fraction(7, 8)),
          (Fraction(3, 40), Fraction(3, 40), Fraction(3, 40)),
          (Fraction(11, 40), Fraction(11, 40), Fraction(17, 20)),
          (Fraction(11, 40), Fraction(17, 20), Fraction(11, 40)),
          (Fraction(17, 20), Fraction(11, 40), Fraction(11, 40))]
weights = [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4),
           Fraction(1, 8), Fraction(1, 24), Fraction(1, 24), Fraction(1, 24)]
assert sum(weights) == 1
res = backward_induction(worlds, weights)
L = res['L']
print("exact L =", L, "=", float(L))
wfloat = [float(w) for w in weights]
rfloat = [[float(x) for x in r] for r in worlds]
Lf, pol = float_induction(rfloat, wfloat)
print("float  L =", Lf, "  err=", abs(float(L) - Lf))
print("root_best:", res['root_best'], "node_best:", res['node_best'])
