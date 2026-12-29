# -*- coding: utf-8 -*-
import os, sys, itertools
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
import exact_static as es

u = F(1, 2); v = F(592, 1000)
f = es.E_poly(1, u, v)
print("poly:", f)
fg = es.grad(f)
for t, g in enumerate(fg):
    print(f"grad {t}:", g)
