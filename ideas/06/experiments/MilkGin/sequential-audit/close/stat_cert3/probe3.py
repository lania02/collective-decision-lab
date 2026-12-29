# -*- coding: utf-8 -*-
"""3 参族探针：多项式与 exp3 一致性核对；参数优化；世界驻点定位（float，非证书）。"""
import os, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize, root

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _ROOT)
sys.path.insert(0, os.path.join(_ROOT, "close"))
sys.path.insert(0, _HERE)

from poly3 import E_poly3
from exact_static import peval, grad
from exp3 import E_batch, grid

# 1) 一致性：E_poly3(Fraction) 与 E_batch(numpy) 在随机点上比较
rng = np.random.default_rng(0)
R = rng.random((200, 3))
for mA, nB, w in [(0.0369, 0.59815, 0.40185), (0.03, 0.6, 0.4), (0.05, 0.5, 0.5)]:
    p0 = [E_poly3(a, F(mA), F(nB), F(w)) for a in range(4)]
    err = 0.0
    for r in R:
        # chamber 由 argmax 分区决定：取 4 个多项式中与 E_batch 最接近者
        e_np = E_batch(r.reshape(1, -1), mA, nB, w)[0]
        e_p = [peval(p, [F(x) for x in r]) for p in p0]
        err = max(err, min(abs(float(x) - e_np) for x in e_p))
    print(f"mA={mA} nB={nB} w={w} 一致性 max|poly-exp3|={err:.2e}")

# 2) 参数优化（Nelder-Mead + SLSQP supE）
def supE(mA, nB, w):
    G = grid(21)
    v = E_batch(G, mA, nB, w)
    best = v.max()
    cons = [{'type': 'ineq', 'fun': lambda r: min(r[0]-r[1]-r[2], r[1]-r[0]-r[2], r[2]-r[0]-r[1]) + 1.0}]
    for si in np.argsort(-v)[:10]:
        r2 = minimize(lambda r: -E_batch(r, mA, nB, w)[0], G[si], method='SLSQP',
                      bounds=[(0, 1)]*3, constraints=cons, options=dict(ftol=1e-15, maxiter=200))
        if -r2.fun > best: best = -r2.fun
    return best

def obj(x):
    mA, nB, w = x
    if not (0 <= mA <= 1 and nB >= 0 and w >= 0 and nB + w <= 1): return 1.0
    return supE(mA, nB, w)

best = None
for x0 in [(0.0369, 0.59815, 0.40185), (0.03, 0.6, 0.4), (0.04, 0.55, 0.45)]:
    r = minimize(obj, x0, method='Nelder-Mead', options={'xatol': 1e-6, 'fatol': 1e-10, 'maxiter': 120})
    print("start", x0, "->", np.round(r.x, 6), "sup=", r.fun)
    if best is None or r.fun < best.fun: best = r
mA, nB, w = best.x
print("BEST", np.round(best.x, 8), "v=", 1-nB-w, "sup=", best.fun)

# 3) 世界驻点定位（最优参数）
polys = [E_poly3(a, F(mA), F(nB), F(w)) for a in range(4)]

def gn(p, r): return np.array([float(peval(gg, r)) for gg in grad(p)])

def peval_np(p, r):
    return sum(float(v)*r[0]**i*r[1]**j*r[2]**k for (i,j,k), v in p.items())

for a, p in enumerate(polys):
    x0 = np.array([0.064]*3) if a == 0 else np.array([0.869, 0.293, 0.293])
    rr = root(lambda r: gn(p, r), x0, method='hybr', options={'xtol': 1e-16})
    if rr.success and np.all((rr.x > -1e-8) & (rr.x < 1+1e-8)):
        H = [[peval(grad(grad(p)[t])[u], [F(v) for v in rr.x]) for u in range(3)] for t in range(3)]
        Hn = np.array([[float(v) for v in row] for row in H])
        print(f"chamber {a}: root={np.round(rr.x, 8)} E={peval_np(p, rr.x):.10f} "
              f"|grad|={np.linalg.norm(rr.fun):.2e} eigH={np.round(np.linalg.eigvalsh(Hn), 5)}")
