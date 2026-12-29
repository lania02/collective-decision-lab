# -*- coding: utf-8 -*-
"""R7 静态混合计划：一般 10 变量计划的 per-chamber regret 多项式（Fraction dict）。

口径（MODEL.md，不改定义）：c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3。
计划参数 x=[a,b,c,d, e,f,g, y,p,q]，对每个设计对 (i,j,k)：
  10 (xi=1,xj=0): [a J_i, b J_j, c J_k, d MAJ]
  01 (xi=0,xj=1): [a J_j, b J_i, c J_k, d MAJ]
  11          : [e/2 J_i, e/2 J_j, f J_k, g MAJ]
  00          : [y/2 J_i, y/2 J_j, p J_k, q MAJ]
每 outcome 权重和为 1（归一化由 LP 保证）。
chamber=argmax 动作 am；R[a]=ACC[am]-ACC[a]。E_poly(am,x) 为该 chamber 内期望悔损。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP)
import exact_static as es  # noqa: E402

PAIRS = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
X = [es.lin([0, 1, 0, 0]), es.lin([0, 0, 1, 0]), es.lin([0, 0, 0, 1])]
ONE = es.lin([1, 0, 0, 0])


def _one_m(t):
    return es.padd(ONE, es.pscale(X[t], -1))


def plan_poly(am, x):
    """chamber am 下的期望悔损多项式（Fraction dict）。x 为 10 个 Fraction/数。"""
    a, b, c, d, e, f, g, y, p, q = [F(v) for v in x]
    R = es.regret_poly(am)
    total = {}
    for (i, j, k) in PAIRS:
        xi, xj = X[i], X[j]
        oxi, oxj = _one_m(i), _one_m(j)
        p10 = es.pmul(xi, oxj); p01 = es.pmul(oxi, xj)
        p11 = es.pmul(xi, xj); p00 = es.pmul(oxi, oxj)
        # outcome 动作权重 -> 动作索引
        w10 = {1+i: a, 1+j: b, 1+k: c, 0: d}
        w01 = {1+j: a, 1+i: b, 1+k: c, 0: d}
        w11 = {1+i: e/2, 1+j: e/2, 1+k: f, 0: g}
        w00 = {1+i: y/2, 1+j: y/2, 1+k: p, 0: q}
        def act(w):
            t = {}
            for ai, wt in w.items():
                t = es.padd(t, es.pscale(R[ai], wt))
            return t
        term = es.padd(
            es.padd(es.pmul(p10, act(w10)), es.pmul(p01, act(w01))),
            es.padd(es.pmul(p11, act(w11)), es.pmul(p00, act(w00))))
        total = es.padd(total, term)
    return es.pscale(total, F(1, 3))


def evaluate(poly, r):
    return es.peval(poly, [F(v) for v in r])
