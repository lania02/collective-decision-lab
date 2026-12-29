# -*- coding: utf-8 -*-
"""符号模型：sympy 枚举候选族 960 策略的 E(h,t,q0,q)（F 单位），导出活动策略间隙多项式。
先核验解析悔损向量与 certify_static.regret_vec 在数值点一致。
"""
import os, sys, itertools
from fractions import Fraction as F
import sympy as sp
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402

DESIGNS = cs.designs_all()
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


def regs_symbolic():
    a = 2 * h - 1
    b = 2 * h - 2 * t
    d = 1 - 2 * q0
    return sp.Matrix([
        [a, 0, b, b],
        [a, b, 0, b],
        [a, b, b, 0],
        [0, d, d, d],
    ])


def E_expr(rule, d):
    P = probs_sym(WORLDS, d)
    R = regs_symbolic()
    alpha = (1 - q) / 3
    e = sp.Integer(0)
    for w in range(3):
        for o in range(len(rule)):
            e += alpha * P[w][o] * R[w, rule[o]]
    for o in range(len(rule)):
        e += q * P[3][o] * R[3, rule[o]]
    return sp.expand(e)


def all_E():
    res = []
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        for rule in itertools.product(range(4), repeat=n_out):
            res.append((d, rule, E_expr(rule, d)))
    return res


def verify_regret_numeric():
    rng = np.random.default_rng(0)
    bad = 0
    for _ in range(200):
        hf = float(rng.uniform(0.5, 1)); tf = float(rng.uniform(0.05, hf)); q0f = float(rng.uniform(0.01, 0.2))
        ws = [[hf, tf, tf], [tf, hf, tf], [tf, tf, hf], [q0f, q0f, q0f]]
        Ranal = np.array(regs_symbolic().subs({h: hf, t: tf, q0: q0f}), dtype=float)
        for w, r in enumerate(ws):
            Rreal = np.array(cs.regret_vec(r), dtype=float) / 0.2  # F 单位
            if np.max(np.abs(Ranal[w] - Rreal)) > 1e-10:
                bad += 1
                print("MISMATCH", r, Ranal[w], Rreal)
    print(f"regret vector check: mismatches={bad}")


if __name__ == "__main__":
    verify_regret_numeric()
    Es = all_E()
    print(f"total rules={len(Es)}")
    # 活动规则样本（按 R5/连续优化）
    target = [
        ((0, 1), (3, 2, 1, 0)),
        ((0, 1), (0, 2, 1, 0)),
        ((0, 1), (0, 2, 1, 1)),
        ((0, 0), (0, 0, 1)),
    ]
    for d, rule in target:
        for d2, rule2, e in Es:
            if d2 == d and rule2 == rule:
                print(f"\n{d} {rule}:")
                print(sp.simplify(e))
                break
