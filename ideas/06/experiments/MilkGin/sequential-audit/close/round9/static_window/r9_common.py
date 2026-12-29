# -*- coding: utf-8 -*-
"""R9 公共模块：复用 R8（只读）工厂/区间工具，构造 6 支撑混合计划的 Fraction 多项式。

口径（MODEL.md，未改定义）：
  c=1/5；动作 0=MAJ,1=J1,2=J2,3=J3；d_0=r1+r2+r3，d_i=1-r_i+r_j+r_l；
  F 单位悔损 R_a = d_a - min_b d_b；h=κ-1；D(κ)={max_i d_i≤κ}。
计划结构（R8B 解码，3 重对称 6 支撑）：
  对角设计 (i,i) 规则 (0,0,1+i)：00→MAJ, mid→MAJ, 11→J_i；权 wd
  对设计 (0,1)/(0,2)/(1,2) 规则见 PAIR_RULE；权 wp；3·wd+3·wp=1。
本模块只做构造/精确求值；上界判定由 cert_r9.py 完成。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R8_STATIC = os.path.join(EXP, "close", "round8", "static_window")
R8_LEAD = os.path.join(EXP, "close", "round8", "lead_check")
sys.path.insert(0, EXP)
sys.path.insert(0, R8_STATIC)
sys.path.insert(0, R8_LEAD)

import gen_plan  # noqa: E402

C5 = F(1, 5)
PAIRS = [(0, 1), (0, 2), (1, 2)]
PAIR_RULE = {(0, 1): (0, 2, 1, 0), (0, 2): (0, 3, 1, 0), (1, 2): (0, 3, 2, 0)}
CHAM = {"MAJ": 0, "J0": 1, "J1": 2, "J2": 3}


def psi_of(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


def build_designs(wd, wp):
    """wd,wp 为 Fraction（每个对角支/对设计支的权）。"""
    wd, wp = F(wd), F(wp)
    designs = []
    for i in range(3):
        designs.append({
            "mu": wd, "kind": "same", "spec": i,
            "weights": [{0: F(1)}, {0: F(1)}, {1 + i: F(1)}],
        })
    for (i, j) in PAIRS:
        rule = PAIR_RULE[(i, j)]
        designs.append({
            "mu": wp, "kind": "pair", "spec": (i, j),
            "weights": [{rule[o]: F(1)} for o in range(4)],
        })
    assert 3 * wd + 3 * wp == 1, (wd, wp)
    return designs


def polys_f(wd, wp):
    """返回 {chamber: F 单位多项式 dict}（acc 单位乘 1/c=5 转 F 单位）。"""
    designs = build_designs(wd, wp)
    out = {}
    for ch, am in CHAM.items():
        acc = gen_plan.build(am, designs)
        out[ch] = {k: v / C5 for k, v in acc.items()}
    return out


def peval(poly, r):
    s = F(0)
    for (a, b, c), v in poly.items():
        s += v * r[0] ** a * r[1] ** b * r[2] ** c
    return s


def poly_linear(poly):
    """拆成常数 / 线性系数 / 二次系数（Fraction）。"""
    const = poly.get((0, 0, 0), F(0))
    lin = [F(0), F(0), F(0)]
    quad = {(1, 1, 0): F(0), (1, 0, 1): F(0), (0, 1, 1): F(0),
            (2, 0, 0): F(0), (0, 2, 0): F(0), (0, 0, 2): F(0)}
    for k, v in poly.items():
        deg = sum(k)
        if deg == 1:
            lin[k.index(1)] = v
        elif deg == 2:
            quad[k] = quad.get(k, F(0)) + v
    return const, lin, quad


def gradient(poly, r):
    """在 r 处数值/有理梯度（Fraction）。"""
    g = [F(0), F(0), F(0)]
    for (a, b, c), v in poly.items():
        if a > 0:
            g[0] += v * a * r[0] ** (a - 1) * r[1] ** b * r[2] ** c
        if b > 0:
            g[1] += v * b * r[1] ** (b - 1) * r[0] ** a * r[2] ** c
        if c > 0:
            g[2] += v * c * r[2] ** (c - 1) * r[0] ** a * r[1] ** b
    return g


def hessian(poly):
    """常数 Hessian（二次多项式），3x3 Fraction。"""
    H = [[F(0)] * 3 for _ in range(3)]
    for (a, b, c), v in poly.items():
        if a >= 2:
            H[0][0] += v * a * (a - 1)
        if b >= 2:
            H[1][1] += v * b * (b - 1)
        if c >= 2:
            H[2][2] += v * c * (c - 1)
        if a >= 1 and b >= 1:
            H[0][1] += v * a * b; H[1][0] += v * a * b
        if a >= 1 and c >= 1:
            H[0][2] += v * a * c; H[2][0] += v * a * c
        if b >= 1 and c >= 1:
            H[1][2] += v * b * c; H[2][1] += v * b * c
    return H


def numeric_sup(designs, kappa, ngrid=25, nface=25, nline=81):
    """候选世界集网格+面+线的数值 sup（仅找候选，不进证书链）。"""
    import numpy as np
    import probe_static_full2 as P2
    h = float(kappa) - 1
    W = P2.candidate_worlds(h, ngrid=ngrid, nface=nface, nline=nline)
    A = {}
    for d in designs:
        dg = d["spec"] if d["kind"] == "pair" else (d["spec"], d["spec"])
        n_out = 3 if d["kind"] == "same" else 4
        arr = np.zeros((n_out, 4))
        for o, w in enumerate(d["weights"]):
            for ai, wt in w.items():
                arr[o, ai] += float(wt)
        arr *= float(d["mu"])
        A[dg] = arr
    v = P2.E_mix(W, A)
    return float(v.max()), W[int(v.argmax())].tolist()
