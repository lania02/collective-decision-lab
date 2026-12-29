# -*- coding: utf-8 -*-
"""静态对偶一般 kappa：支撑族结构 = 轨道 (h,t,t) 三排列等权 (1-q)/3 + 对角 (q0,q0,q0) 权 q。
对若干有理 kappa，用 LP(边界密集世界集) 找近似支撑 -> 有理化 -> Fraction 精确复核 L_s
(static/certify_static.lower_bound_exact, 枚举 6 设计 x 960 规则)。
输出 static_dual_general_k.json。
"""
import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))))
import sys, json, numpy as np
from fractions import Fraction as Fr
from scipy.optimize import linprog
sys.path.insert(0, _os.path.join(_ROOT, 'static'))
import certify_static as cs
import static_prior_boundary2 as spb
import static_best_prior as sbp

HERE = _os.path.dirname(_os.path.abspath(__file__))

def rx(x, den=200):
    return Fr(x).limit_denominator(den)

def q(x):
    return Fr(str(x))

def feasibility(r, k):
    r1, r2, r3 = r
    return all(0 <= x <= 1 for x in r) and max(1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2) <= k

def main():
    out = {}
    for ks in ['1.65', '1.7', '1.75', '1.8']:
        k = float(ks); K = q(ks) if '/' not in ks else Fr(ks)
        if abs(float(K) - k) > 1e-15:
            K = Fr(ks).limit_denominator(1000)
        h = K - 1
        W = spb.worlds(k, N=48)
        E, _ = sbp.Emat(W); ns, nw = E.shape
        cobj = np.zeros(nw + 1); cobj[-1] = -1
        Aub = np.hstack([-E, np.ones((ns, 1))]); bub = np.zeros(ns)
        Aeq = np.zeros((1, nw + 1)); Aeq[0, :nw] = 1; beq = np.array([1.0])
        res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                      bounds=[(0, None)] * nw + [(None, None)], method='highs')
        lam = res.x[:nw]; v = res.x[-1]
        sup = np.where(lam > 1e-8)[0]
        worlds = []; wts = []
        for i in sup:
            worlds.append([rx(float(x)) for x in W[i]]); wts.append(rx(float(lam[i]), 1000))
        # sum weights to 1 (rescale last)
        s = sum(wts); wts = [w / s for w in wts]
        ok = all(feasibility([float(x) for x in w], k + 1e-9) for w in worlds)
        L, info = cs.lower_bound_exact(worlds, wts)
        rec = dict(kappa=ks, lp_val_c=float(v / 0.2), L_acc=str(L), L_c=str(L * 5),
                   L_c_float=float(L / 0.2), feasible=bool(ok),
                   worlds=[[str(x) for x in w] for w in worlds],
                   weights=[str(w) for w in wts],
                   design=list(map(str, info[0])), rule=list(map(str, info[1])))
        out[ks] = rec
        print(f"k={ks}: LP/c={v/0.2:.6f} exact L/c={float(L/0.2):.6f} feasible={ok} support={len(worlds)}")
        for w, ww in zip(worlds, wts):
            print('   ', [str(x) for x in w], str(ww))
    json.dump(out, open(_os.path.join(HERE, 'static_dual_general_k.json'), 'w'), indent=1)

if __name__ == '__main__':
    main()

