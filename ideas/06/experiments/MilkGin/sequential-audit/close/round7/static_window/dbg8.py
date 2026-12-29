# -*- coding: utf-8 -*-
import os, sys
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
import exact_static as es
for am in range(4):
    f = es.E_poly(am, F(1,2), F(1,2))
    deg = {sum(k) for k in f}
    print(am, "degrees", sorted(deg), "keys", sorted(f.items(), key=lambda kv:-sum(kv[0])))
