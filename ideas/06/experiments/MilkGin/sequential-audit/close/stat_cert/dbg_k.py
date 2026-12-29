import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
import sys, os
from fractions import Fraction as F
import numpy as np
BASE = _ROOT
sys.path.insert(0, os.path.join(BASE, "seq"))
import seq_poly as sp
from exact_static import peval, grad

M = F(369,10000); N = F(11963,20000)
p = sp.E_poly(0, M, N)
g = grad(p)
x = [F(64159,1000000)]*3
Fhat = [peval(gg, x) for gg in g]
print("Fhat", [float(v) for v in Fhat])
H = [[peval(grad(g[t])[u], x) for u in range(3)] for t in range(3)]
print("H=")
for row in H: print("  ", [float(v) for v in row])
print("eig", np.linalg.eigvalsh(np.array([[float(v) for v in row] for row in H])))
# Y = inv H
Y = np.linalg.inv(np.array([[float(v) for v in row] for row in H]))
print("Y=", np.round(Y,5))
print("xhat - Y Fhat =", np.array(x) - Y @ np.array([float(v) for v in Fhat]))

# chamber 3 root
p3 = sp.E_poly(3, M, N)
g3 = grad(p3)
x3 = [F(292889,1000000), F(292889,1000000), F(869357,1000000)]
F3 = [peval(gg, x3) for gg in g3]
print("\nch3 Fhat", [float(v) for v in F3])
H3 = [[peval(grad(g3[t])[u], x3) for u in range(3)] for t in range(3)]
print("eig H3", np.linalg.eigvalsh(np.array([[float(v) for v in row] for row in H3])))
Y3 = np.linalg.inv(np.array([[float(v) for v in row] for row in H3]))
print("xhat - Y Fhat =", np.array(x3) - Y3 @ np.array([float(v) for v in F3]))
