# -*- coding: utf-8 -*-
"""R7 探索 3：数值优化 3 参对称计划，定位驻点参数/活跃世界/参数梯度（诊断，非证书）。

口径同 explore_epoly；v=1-n-w。D(2) 松域，取 [0,1]^3 分层网格 + 随机池。
"""
import os, sys
import numpy as np
from scipy.optimize import minimize

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)

C = 0.2


def accs(R):
    r0, r1, r2 = R[:, 0], R[:, 1], R[:, 2]
    return np.stack([1 - C*(r0+r1+r2),
                      1-C+C*(r0-r1-r2),
                      1-C+C*(r1-r0-r2),
                      1-C+C*(r2-r0-r1)], axis=1)


def E_chamber(R, a, m, n, w):
    v = 1 - n - w
    A = accs(R)
    Reg = [A[:, a] - A[:, b] for b in range(4)]  # regret R_b = acc_a - acc_b
    total = np.zeros(len(R))
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        ri, rj, rl = R[:, i], R[:, j], R[:, l]
        b1 = ri*(ri*Reg[i+1] + (1-ri)*(m*Reg[0] + (1-m)/2*Reg[j+1] + (1-m)/2*Reg[l+1]))
        bj = rj*Reg[j+1] + (1-rj)*(n*Reg[0] + w*Reg[l+1] + v*Reg[j+1])
        bl = rl*Reg[l+1] + (1-rl)*(n*Reg[0] + w*Reg[j+1] + v*Reg[l+1])
        b0 = (1-ri)*(bj+bl)/2
        total = total + b1 + b0
    return total/3


def E_all(R, m, n, w):
    return np.stack([E_chamber(R, a, m, n, w) for a in range(4)], axis=1)


def make_pool(n_random=200000, seed=7):
    rng = np.random.default_rng(seed)
    S = rng.random((n_random, 3))
    ok = np.ones(len(S), bool)
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        ok &= (1 - C + C*(S[:, i]-S[:, j]-S[:, l])) >= 0.6 - 1e-12
    S = S[ok]
    # 分层网格：对角线 (x,x,x) 与 (t,t,s)
    grid = np.linspace(0, 1, 41)
    diag = np.stack([grid]*3, axis=1)
    tt, ss = np.meshgrid(grid, grid)
    stratB = np.stack([tt.ravel(), tt.ravel(), ss.ravel()], axis=1)
    stratB2 = stratB[:, [0, 2, 1]]
    return np.vstack([S, diag, stratB, stratB2])


POOL = make_pool()
print("pool size:", len(POOL))


def objective(p):
    m, n, w = p
    return E_all(POOL, m, n, w).max()


def report(p, tag=""):
    E = E_all(POOL, *p)
    vals = E.max(axis=1)
    i = int(np.argmax(vals))
    act = np.where(vals > vals.max() - 1e-7)[0]
    print(f"[{tag}] m={p[0]:.6f} n={p[1]:.6f} w={p[2]:.6f} v={1-p[1]-p[2]:.6f} "
          f"maxE={vals.max():.10f} n_active={len(act)}")
    for k in act[:8]:
        chamber = int(np.argmax(E[k]))
        print(f"   r={np.round(POOL[k],6)} chamber={chamber} E={vals[k]:.10f}")
    return vals


if __name__ == "__main__":
    best = None
    for p0 in [(0.036883, 0.59815, 0.40185), (0.05, 0.6, 0.4), (0.0, 0.6, 0.4),
               (0.1, 0.55, 0.45), (0.03, 0.62, 0.38)]:
        res = minimize(objective, p0, method="SLSQP",
                       bounds=[(0, 1), (0, 1), (0, 1)],
                       constraints=[{"type": "ineq", "fun": lambda p: 1-p[1]-p[2]}],
                       options={"maxiter": 300, "ftol": 1e-12})
        if best is None or res.fun < best.fun:
            best = res
        print(f"start {p0} -> f={res.fun:.10f} p={np.round(res.x,6)}")
    print("\n=== best ===")
    report(best.x, "best")
    np.save(os.path.join(_HERE, "pool_best.npy"), POOL)
    m, n, w = best.x
    E = E_all(POOL, m, n, w)
    vals = E.max(axis=1)
    act = np.where(vals > vals.max() - 1e-6)[0]
    # 参数梯度（解析：E 对 m,n,w 线性，取活跃世界各 chamber 偏导）
    print("\nactive world count (tol 1e-6):", len(act))
