# -*- coding: utf-8 -*-
"""R9 族先验区间核验：腔室/可行域区间检查 + 960 策略 E 区间枚举（Fraction 端点）。

所有结论性算术均为 Fraction；float 仅来自 scipy 候选根与中心对照。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8)

import rigid  # noqa: E402
import policy_E as pe  # noqa: E402
from ivutil import IV, iev  # noqa: E402

VV = [rigid.kkt_mu.t, rigid.kkt_mu.q0, rigid.kkt_mu.q]


def chamber_check(x0, radius, h_iv):
    """腔室/可行域区间检查。返回 (ok, list[msg])。"""
    X = [IV(x0[k] - F(radius[k]), x0[k] + F(radius[k])) for k in range(4)]
    t, q0, q, mu = X
    msgs = []
    ok = True

    def chk(name, cond):
        nonlocal ok
        msgs.append(f"{name}: {'OK' if cond else 'FAIL'}")
        ok = ok and cond

    chk("t∈[0,1]", t.lo >= 0 and t.hi <= 1)
    chk("q0∈[0,1]", q0.lo >= 0 and q0.hi <= 1)
    chk("q∈[0,1]", q.lo >= 0 and q.hi <= 1)
    chk("μ∈[0,1]", mu.lo >= 0 and mu.hi <= 1)
    chk("t≤h", t.hi <= h_iv.lo)
    chk("q0≤h", q0.hi <= h_iv.lo)
    chk("q0<1/2", q0.hi < F(1, 2))
    # 轨道世界 d=1−h+2t ≤ 1+h  ⟺ t≤h（已检）；对角世界 d=1+q0 ≤ 1+h ⟺ q0≤h（已检）
    return ok, msgs, X


def enumerate_E(x0, radius, h_iv):
    """960 策略区间枚举。返回 list[(d, rule, lo:Fraction, hi:Fraction, center:float)]。"""
    X = [IV(x0[k] - F(radius[k]), x0[k] + F(radius[k])) for k in range(3)]
    subs = {rigid.h: h_iv, VV[0]: X[0], VV[1]: X[1], VV[2]: X[2]}
    out = []
    for d, rule, e in pe.all_E():
        iv = iev(e, subs)
        out.append((d, rule, iv.lo, iv.hi))
    return out


def classify(entries, Lc, tol=1e-4):
    """中心 float 对照：划分 tie / non-tie（仅报告用）。"""
    ties, nontie = [], []
    for d, rule, lo, hi in entries:
        center = float(lo + hi) / 2
        if abs(center - Lc) <= tol:
            ties.append((d, rule, lo, hi))
        else:
            nontie.append((d, rule, lo, hi))
    return ties, nontie


def lower_bound(entries):
    """L0 = min_s lo(E_s)（Fraction 区间下界）。"""
    return min(lo for _, _, lo, _ in entries)


# ---- y 中心型（有效包络：多项式在 y=x−m 坐标下全展开，再粗扩张）----
import sympy as sp  # noqa: E402

_Y = sp.symbols("yh yt yq0 yq", real=True)


def _y_expand(e, m):
    """把 e 在中心 m 处展开为 y=m 偏移坐标的多项式。m: dict symbol->Fraction。"""
    subs = {}
    for sym, yy in zip([rigid.h, VV[0], VV[1], VV[2]], _Y):
        subs[sym] = sp.Rational(m[sym].numerator, m[sym].denominator) + yy
    return sp.expand(e.subs(subs))


def enumerate_E_centered(x0, radius, h_iv):
    """中心型区间枚举（有效）。中心 m 取盒中心；y 区间为偏移量。"""
    X = [IV(x0[k] - F(radius[k]), x0[k] + F(radius[k])) for k in range(3)]
    m = {rigid.h: h_iv.center(), VV[0]: X[0].center(), VV[1]: X[1].center(), VV[2]: X[2].center()}
    yiv = [IV(-h_iv.width() / 2, h_iv.width() / 2),
           IV(-F(radius[0]), F(radius[0])),
           IV(-F(radius[1]), F(radius[1])),
           IV(-F(radius[2]), F(radius[2]))]
    subs = dict(zip(_Y, yiv))
    out = []
    for d, rule, e in pe.all_E():
        ey = _y_expand(e, m)
        iv = iev(ey, subs)
        out.append((d, rule, iv.lo, iv.hi))
    return out
