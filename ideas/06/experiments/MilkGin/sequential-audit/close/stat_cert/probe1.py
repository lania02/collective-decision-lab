import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Probe: build per-chamber polynomials, locate stationary points numerically."""
import sys, os
from fractions import Fraction as F
import numpy as np
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import seq_poly as sp
from exact_static import peval, grad

M = F(369, 10000)
N = F(11963, 20000)

polys = [sp.E_poly(a, M, N) for a in range(4)]
for a, p in enumerate(polys):
    print(f"chamber {a}: {len(p)} monomials, sample={list(p.items())[:3]}")

def peval_np(p, r):
    s = 0.0
    for (i,j,k), v in p.items():
        s += float(v) * r[0]**i * r[1]**j * r[2]**k
    return s

def grad_poly(p, r):
    g = grad(p)
    return np.array([float(peval_np(gg, r)) for gg in g])

def hess_poly(p, r):
    g = grad(p)
    H = np.zeros((3,3))
    for t in range(3):
        h = grad(g[t])
        for u in range(3):
            H[t,u] = float(peval_np(h[u], r))
    return H

# known max point
pt = np.array([0.29289, 0.29289, 0.86936])
for a, p in enumerate(polys):
    print(f"chamber {a}: E={peval_np(p,pt):.9f} grad={np.round(grad_poly(p,pt),6)}")
    H = hess_poly(p, pt)
    print("  H=", np.round(H,5), "eig=", np.round(np.linalg.eigvalsh(H),5))

# maximize each polynomial over cube (unconstrained), locate stationary roots
from scipy.optimize import root, minimize
for a, p in enumerate(polys):
    print(f"\n=== chamber {a} ===")
    for x0 in [np.array([1/3,1/3,1/3]), np.array([0.29,0.29,0.87]),
               np.array([0.87,0.29,0.29]), np.array([0.29,0.87,0.29]),
               np.array([0.064,0.064,0.064]), np.array([0.5,0.25,0.25])]:
        r = root(lambda r: grad_poly(p, r), x0, method='hybr')
        if r.success:
            x = r.x
            if np.all((x >= -1e-9) & (x <= 1+1e-9)):
                print(f"  root at {np.round(x,6)} E={peval_np(p,x):.9f} gradnorm={np.linalg.norm(r.fun):.2e}")
