# -*- coding: utf-8 -*-
"""R11 探针（[数值]，不进证明链）：多世界先验 LP 在条带 [2/3, h_q+1/30] 附近
定位最优先验下界 Lp 与 ψ(h) 的差；输出支撑世界/权重候选（供精确复核）。

LP：max_λ min_σ E_λ[σ]，λ≥0, Σλ=1；世界 = 边界网格 N=60 + 轨道/对角候选线。
复用 round5/static_prior_boundary2.py 的 worlds 与 static_best_prior.Emat（只读）。
"""
import os, sys
import numpy as np
from fractions import Fraction as F
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
R5 = os.path.normpath(os.path.join(HERE, '..', '..', 'round5'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
sys.path.insert(0, R5)
import static_best_prior as sbp  # noqa: E402
import static_prior_boundary2 as spb  # noqa: E402


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


HQ = float((5 + __import__('sympy').sqrt(105)) / 24)
points = [2 / 3, 0.667, HQ + 1 / 30, 0.67, 0.675, 0.68]
for h in points:
    k = 1 + h
    W = spb.worlds(k, N=60)
    E, names = sbp.Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw + 1); cobj[-1] = -1
    Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
    Aeq = np.zeros((1, nw + 1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * nw + [(None, None)], method='highs')
    v_c = res.x[-1] / 0.2
    sup = res.x[:nw] > 1e-8
    print(f"\nh={h:.6f} κ={k:.5f} worlds={nw} supp={sup.sum()} "
          f"Lp/c={v_c:.6f} ψ={psi(h):.6f} diff={v_c-psi(h):+.6f}")
    for i in np.where(sup)[0]:
        print('    ', np.round(W[i], 4), round(res.x[i], 5))
