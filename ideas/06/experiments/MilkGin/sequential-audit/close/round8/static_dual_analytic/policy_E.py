# -*- coding: utf-8 -*-
"""960 策略 E_s(h,t,q0,q) 符号式构建 + 中心/区间求值（F 单位）。"""
import os, sys, itertools
import sympy as sp

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402

h, t, q0, q = sp.symbols("h t q0 q", real=True)
WORLDS = [[h, t, t], [t, h, t], [t, t, h], [q0, q0, q0]]
DESIGNS = cs.designs_all()


def _probs(d):
    k, l = d; out = []
    for r in WORLDS:
        if k == l:
            ri = r[k]; out.append([(1 - ri) ** 2, 2 * ri * (1 - ri), ri ** 2])
        else:
            ri, rj = r[k], r[l]
            out.append([(1 - ri) * (1 - rj), (1 - ri) * rj, ri * (1 - rj), ri * rj])
    return out


def _regs():
    a = 2 * h - 1; b = 2 * h - 2 * t; d = 1 - 2 * q0
    return sp.Matrix([[a, 0, b, b], [a, b, 0, b], [a, b, b, 0], [0, d, d, d]])


_CACHE = {}


def all_E():
    if "E" in _CACHE:
        return _CACHE["E"]
    P = {d: _probs(d) for d in DESIGNS}
    R = _regs()
    res = []
    for d in DESIGNS:
        n_out = 3 if d[0] == d[1] else 4
        for rule in itertools.product(range(4), repeat=n_out):
            e = sp.Integer(0)
            for w in range(3):
                for o in range(n_out):
                    e += (1 - q) / 3 * P[d][w][o] * R[w, rule[o]]
            for o in range(n_out):
                e += q * P[d][3][o] * R[3, rule[o]]
            res.append((d, rule, sp.expand(e)))
    _CACHE["E"] = res
    return res


def center_eval(x, hf):
    subs = {h: hf, t: x[0], q0: x[1], q: x[2]}
    out = []
    for d, rule, e in all_E():
        out.append((d, rule, float(e.subs(subs))))
    return out
