# -*- coding: utf-8 -*-
"""核对 numpy E 与 sympy 表达式在已知驻点一致；打印活跃世界的 r 梯度/参数梯度。"""
import os, sys
import numpy as np
from fractions import Fraction as F
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from explore_epoly import Es, x, y, z, m, n, w
from opt_num import E_all, POOL

MA, NB, WB = F(36883, 10**6), F(11963, 20000), F(8037, 20000)
p0 = [F(64161, 10**6)] * 3
p1 = [F(2928841, 10**7), F(2928841, 10**7), F(8693537, 10**7)]

for tag, r in (("p0", p0), ("p1", p1)):
    Esv = []
    for a, E in enumerate(Es):
        v = E.subs({x: r[0], y: r[1], z: r[2], m: MA, n: NB, w: WB})
        Esv.append(float(v))
    En = E_all(np.array([[float(v) for v in r]]), float(MA), float(NB), float(WB))[0]
    print(tag, "sympy", np.round(Esv, 10), "numpy", np.round(En, 10))

# best params from opt_num
p = (0.038739, 0.598036, 0.401964)
E = E_all(POOL, *p)
vals = E.max(axis=1)
order = np.argsort(vals)[::-1][:12]
print("\nTop worlds at best params:")
for k in order:
    print(f"  r={np.round(POOL[k],6)} chamber={int(np.argmax(E[k]))} E={vals[k]:.10f}")
