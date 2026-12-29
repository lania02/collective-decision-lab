# -*- coding: utf-8 -*-
"""R10 scratch（[数值]，非证书）：多世界先验 LP 在 h≈2/3 附近能否保持 ≥ψ。

LP：max_λ min_σ E_λ[σ]，λ≥0, Σλ=1，世界取 D(κ) 网格 + 轨道/对角候选族。
v/c 与 ψ(h) 比较；仅指示性，不进证明链。复用 R5 static_best_prior / static_prior_boundary2。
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


for h in [0.65, 0.66, 2 / 3, 0.667, 0.669, 0.675]:
    k = 1 + h
    W = spb.worlds(k, N=40)
    E, names = sbp.Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw + 1); cobj[-1] = -1
    Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
    Aeq = np.zeros((1, nw + 1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * nw + [(None, None)], method='highs')
    v_c = res.x[-1] / 0.2
    sup = res.x[:nw] > 1e-8
    print(f"h={h:.6f} κ={k:.5f} worlds={nw} supp={sup.sum()} "
          f"LP best prior/c={v_c:.6f} ψ={psi(h):.6f} diff={v_c-psi(h):+.6f}")
    for i in np.where(sup)[0][:6]:
        print('    ', np.round(W[i], 4), round(res.x[i], 5))
