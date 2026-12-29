# -*- coding: utf-8 -*-
"""R7 KKT 消元：档 I/II 绑定轨道 E_A,E_B 的符号多项式、梯度、消元理想与次数。
族（F 单位）：W1=(h,t,t),W2=(t,h,t),W3=(t,t,h) 各权 (1-q)/3；W4=(q0,q0,q0) 权 q。
"""
import os, sys, itertools
import sympy as sp

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))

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
    return sp.Matrix([[a, 0, b, b], [a, b, 0, b], [a, b, b, 0], [0, d, d, d]])


def E_sym(rule, d=(0, 1)):
    P = probs_sym(WORLDS, d)
    R = regs_sym()
    alpha = (1 - q) / 3
    e = sp.Integer(0)
    for w in range(3):
        for o in range(len(rule)):
            e += alpha * P[w][o] * R[w, rule[o]]
    for o in range(len(rule)):
        e += q * P[3][o] * R[3, rule[o]]
    return sp.expand(sp.simplify(e))


REGIMES = {
    "I": {"A": (3, 2, 1, 0), "B": (0, 2, 1, 0)},
    "II": {"A": (3, 2, 1, 1), "B": (0, 2, 1, 1)},
}


def grad(e, vars_):
    return [sp.diff(e, v) for v in vars_]


def analyze(regime):
    rules = REGIMES[regime]
    E_A = E_sym(rules["A"])
    E_B = E_sym(rules["B"])
    diff = sp.simplify(E_A - E_B)
    vars_ = [t, q0, q]
    gA, gB = grad(E_A, vars_), grad(E_B, vars_)
    # 平行条件：gA, gB 各分量成比例 -> 2x2 minors
    minors = []
    for i in range(3):
        for j in range(i + 1, 3):
            minors.append(sp.simplify(gA[i] * gB[j] - gA[j] * gB[i]))
    return dict(E_A=E_A, E_B=E_B, diff=diff, gA=gA, gB=gB, minors=minors)


if __name__ == "__main__":
    for reg in ["I", "II"]:
        a = analyze(reg)
        print(f"\n===== regime {reg} =====")
        print("diff =", sp.factor(a["diff"]))
        for k, m in enumerate(a["minors"]):
            print(f"minor {k} =", sp.factor(m))
