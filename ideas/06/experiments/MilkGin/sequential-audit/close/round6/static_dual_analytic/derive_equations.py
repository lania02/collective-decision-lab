# -*- coding: utf-8 -*-
"""导出活动策略轨道的符号 E 多项式（F 单位），并数值核验族内最优的 KKT 驻点条件。

符号模型（h=κ−1）：
  W1=(h,t,t), W2=(t,h,t), W3=(t,t,h) 各权 (1-q)/3；W4=(q0,q0,q0) 权 q。
  悔损向量（F 单位，已核验与 certify_static.regret_vec 一致）：
    R1=(2h-1, 0, 2h-2t, 2h-2t)
    R2=(2h-1, 2h-2t, 0, 2h-2t)
    R3=(2h-1, 2h-2t, 2h-2t, 0)
    R4=(0, 1-2q0, 1-2q0, 1-2q0)

KKT（族内 max-min）：活动轨道 i 满足 E_i=L；存在 μ_i≥0, Σμ=1 使 Σμ_i ∇_x E_i=0，x=(t,q0,q)。
"""
import os, sys, json, itertools
import numpy as np
import sympy as sp
from scipy.optimize import linprog

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402
import fast_eval  # noqa: E402

h, t, q0, q = sp.symbols("h t q0 q", real=True)
WORLDS = [[h, t, t], [t, h, t], [t, t, h], [q0, q0, q0]]


def probs_sym(worlds, d):
    k, l = d
    out = []
    for r in worlds:
        if k == l:
            ri = r[k]
            out.append([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2])
        else:
            ri, rj = r[k], r[l]
            out.append([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj])
    return out


def regs_sym():
    a = 2 * h - 1
    b = 2 * h - 2 * t
    d = 1 - 2 * q0
    return sp.Matrix([
        [a, 0, b, b], [a, b, 0, b], [a, b, b, 0], [0, d, d, d]])


def E_sym(rule, d):
    P = probs_sym(WORLDS, d)
    R = regs_sym()
    alpha = (1 - q) / 3
    e = sp.Integer(0)
    for w in range(3):
        for o in range(len(rule)):
            e += alpha * P[w][o] * R[w, rule[o]]
    for o in range(len(rule)):
        e += q * P[3][o] * R[3, rule[o]]
    return sp.expand(e)


ACTIVE = {
    "pure_orbit": [((0, 0), (0, 0, 1))],
    "regime_I": [((0, 1), (3, 2, 1, 0)), ((0, 1), (0, 2, 1, 0))],
    "regime_II": [((0, 1), (3, 2, 1, 1)), ((0, 1), (3, 2, 1, 2)),
                  ((0, 1), (0, 2, 1, 1)), ((0, 1), (0, 2, 1, 2))],
}


def poly_str(e):
    return sp.pretty(e, use_unicode=False)


def kkt_check(hf, tol=1e-7):
    """族内最优 x* 上，核验活动集梯度可被非负 μ 消去。"""
    o = fast_eval.optimize(hf)
    x = np.array([o["t"], o["q0"], o["q"]])
    E, meta = fast_eval.all_E(hf, *x)
    lo = E.min()
    idx = np.where(E <= lo + tol)[0]
    # 数值梯度（中心差分）
    grad = np.zeros((len(idx), 3))
    eps = 1e-6
    for k, xi in enumerate(x):
        for j, sign in enumerate((-1, 1)):
            xp = x.copy(); xp[k] = xi + sign * eps
            Ep, _ = fast_eval.all_E(hf, xp[0], xp[1], xp[2])
            grad[:, k] += sign * Ep[idx] / (2 * eps)
    m = len(idx)
    # 找 μ≥0, Σμ=1, G μ ≈ 0；min 残差 l1
    cobj = np.zeros(m + 3)
    # 变量 μ[0:m], slack[3]（各梯度分量 l1 松弛）
    Aeq = np.zeros((1, m + 3)); Aeq[0, :m] = 1
    beq = np.array([1.0])
    Aub = np.zeros((2 * 3, m + 3)); bub = np.zeros(2 * 3)
    for k in range(3):
        Aub[k, :m] = grad[:, k]; Aub[k, m + k] = -1
        Aub[3 + k, :m] = -grad[:, k]; Aub[3 + k, m + k] = -1
    cobj[m:] = 1
    res = linprog(cobj, A_ub=Aub, b_ub=bub, A_eq=Aeq, b_eq=beq,
                  bounds=[(0, None)] * m + [(0, None)] * 3, method="highs")
    mu = res.x[:m]
    resid = res.fun
    return dict(h=hf, x=[float(v) for v in x], L=float(lo), n_active=int(m),
                mu=[float(v) for v in mu], kkt_resid=float(resid),
                active=[[list(meta[i][0]), list(meta[i][1]), float(E[i])] for i in idx])


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    # 符号多项式导出
    polys = {}
    for regime, rules in ACTIVE.items():
        polys[regime] = []
        for d, rule in rules:
            e = E_sym(rule, d)
            polys[regime].append(dict(design=list(d), rule=list(rule),
                                      E=str(sp.expand(e)), E_pretty=poly_str(e)))
    # KKT 数值核验若干点
    kkt = {}
    for ks in ["1.7", "1.75", "1.8", "1.9", "2"]:
        kkt[ks] = kkt_check(float(ks) - 1)
        print(f"h={kkt[ks]['h']:.2f}: L/c={kkt[ks]['L']:.6f} nactive={kkt[ks]['n_active']} "
              f"KKT resid={kkt[ks]['kkt_resid']:.2e} mu={np.round(kkt[ks]['mu'],3)}")
    out = dict(symbolic=polys, kkt=kkt)
    json.dump(out, open(os.path.join(here, "equations.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print("equations.json written.")


if __name__ == "__main__":
    main()
