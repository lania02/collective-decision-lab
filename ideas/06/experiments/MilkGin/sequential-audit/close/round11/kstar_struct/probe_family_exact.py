# -*- coding: utf-8 -*-
"""R11 探针（精确枚举 + 数值 LP 定位）：新有理先验族在条带内能否认证 F_s≥ψ。

流程（每点）：
  1. scipy LP 在边界网格 + 轨道/对角线上定位最优先验支撑（[数值]，不进证明链）；
  2. 支撑世界/权重有理化（limit_denominator），用 static/certify_static.lower_bound_exact
     枚举 960 条纯静态策略，得 Fraction 精确 L；
  3. L/c 与 ψ(h) 在 Q(√105)（右端点）或有理数上比较，报告 diff。
另试 R5/R9 解析 4 世界族 ((h,t,t) 排列 + 对角 (q0,q0,q0)) 的就近参数。
"""
import os, sys
import numpy as np
from fractions import Fraction as F
import sympy as sp
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
R5 = os.path.normpath(os.path.join(HERE, '..', '..', 'round5'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
sys.path.insert(0, R5)
import certify_static as cs  # noqa: E402
import static_best_prior as sbp  # noqa: E402
import static_prior_boundary2 as spb  # noqa: E402

HQ = sp.simplify((5 + sp.sqrt(105)) / 24)
POINTS = [sp.Rational(2, 3), sp.Rational(667, 1000), HQ + sp.Rational(1, 30),
          sp.Rational(67, 100), sp.Rational(675, 1000)]


def psi_expr(h):
    return 2 * h - 1 + h ** 2 * (1 - 2 * h) / 3 + sp.Rational(2, 81)


def lp_support(h):
    k = 1 + float(h)
    W = spb.worlds(k, N=60)
    E, _ = sbp.Emat(W)
    ns, nw = E.shape
    cobj = np.zeros(nw + 1); cobj[-1] = -1
    Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
    Aeq = np.zeros((1, nw + 1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * nw + [(None, None)], method='highs')
    lam = res.x[:nw]
    sup = np.where(lam > 1e-8)[0]
    worlds = [[F(float(x)).limit_denominator(1000) for x in W[i]] for i in sup]
    wts = [F(float(lam[i])).limit_denominator(1000) for i in sup]
    s = sum(wts); wts = [w / s for w in wts]
    return worlds, wts, float(res.x[-1] / 0.2), len(sup)


def feasible(worlds, k):
    for r in worlds:
        if not cs.feasible_world([float(x) for x in r]):
            return False
    return True


def main():
    out = []
    for h in POINTS:
        worlds, wts, lp_vc, nsup = lp_support(h)
        L, info = cs.lower_bound_exact(worlds, wts)
        Lc = L / F(1, 5)
        psi = sp.simplify(psi_expr(h))
        diff = sp.simplify(Lc - psi)
        ok = feasible(worlds, 1 + float(h))
        rec = dict(h=str(h), h_f=float(h), lp_Lc=lp_vc, exact_Lc=str(Lc),
                   exact_Lc_f=float(Lc), psi=str(psi), diff=str(diff),
                   diff_f=float(diff), diff_positive=bool(diff > 0),
                   n_support=nsup, feasible=ok,
                   worlds=[[str(x) for x in w] for w in worlds],
                   weights=[str(w) for w in wts],
                   design=list(map(str, info[0])), rule=list(map(str, info[1])))
        out.append(rec)
        print(f"h={float(h):.6f} supp={nsup} LP L/c={lp_vc:.6f} exact L/c={float(Lc):.6f} "
              f"ψ={float(psi):.6f} diff={float(diff):+.6f} feasible={ok}")
    import json
    json.dump(out, open(os.path.join(HERE, 'probe_family_exact.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False, default=str)


if __name__ == '__main__':
    main()
