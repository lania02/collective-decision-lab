# -*- coding: utf-8 -*-
"""R9 严格（无浮点）KKT 系统封装：Fraction 端点区间 + 精确有理逆。

承接 R8 `kkt_mu`（乘子形式 4 变量 x=(t,q0,q,μ)）：
  F = [E_A−E_B, μ gA_t+(1−μ)gB_t, μ gA_q0+(1−μ)gB_q0, μ gA_q+(1−μ)gB_q]

与 R8 区别：
  - Jacobian 在有理中心处精确求值（Fraction），逆由伴随阵/行列式精确给出，
    不再使用 `np.linalg.inv` 浮点逆；
  - Krawczyk 算子全部 Fraction 区间算术（`ivutil.IV`），浮点仅用于找候选根。
"""
import os, sys
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
sys.path.insert(0, EXP)
sys.path.insert(0, R8)

import kkt_mu  # noqa: E402
from ivutil import IV, iev  # noqa: E402

XV = kkt_mu.XV  # (t, q0, q, mu)
h = kkt_mu.h
_B = {}


def build(regime):
    if regime not in _B:
        _B[regime] = kkt_mu.build(regime)
    return _B[regime]


def to_frac(expr):
    """sympy Rational/Number -> Fraction。"""
    if expr.is_Rational:
        return F(expr.p, expr.q)
    raise ValueError(f"non-rational expr {expr}")


def exact_root(hf, xf, denom=10 ** 6):
    """浮点候选根 -> 有理中心（分母 1/denom）。仅作候选，残差由 Krawczyk 中心项吸收。"""
    h0 = F(hf).limit_denominator(denom)
    x0 = [F(v).limit_denominator(denom) for v in xf]
    return h0, x0


def exact_J(regime, h0, x0):
    """J0[i][j] = ∂F_i/∂x_j 在 (h0, x0) 的精确 Fraction。"""
    b = build(regime)
    subs = {h: h0}
    for i, v in enumerate(XV):
        subs[v] = x0[i]
    J = []
    for f in b["F"]:
        row = [to_frac(f.diff(v).subs(subs)) for v in XV]
        J.append(row)
    return J


def exact_inv(M):
    """4x4 方阵精确逆（伴随阵/行列式）。返回 (Minv, det)。"""
    n = len(M)
    det = _det(M)
    if det == 0:
        raise ZeroDivisionError("singular at rational center")
    adj = [[F(0) for _ in range(n)] for _ in range(n)]
    for i in range(n):
        for j in range(n):
            # 余子式 C_{j,i} 放入 adj[i][j]
            minor = [row[:j] + row[j + 1:] for row in (M[:i] + M[i + 1:])]
            adj[j][i] = ((-1) ** (i + j)) * _det(minor) / det
    return adj, det


def _det(M):
    n = len(M)
    if n == 1:
        return M[0][0]
    if n == 2:
        return M[0][0] * M[1][1] - M[0][1] * M[1][0]
    if n == 3:
        return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
                - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
                + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))
    # 4x4：拉普拉斯按首行
    s = F(0)
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        s += ((-1) ** j) * M[0][j] * _det(minor)
    return s


def residual(regime, h0_iv, x0):
    """G(x0) 精确求值（h0 可为点 Fraction 或 IV）。返回 list[IV]。"""
    b = build(regime)
    t, q0, q, mu = kkt_mu.t, kkt_mu.q0, kkt_mu.q, kkt_mu.mu
    subs = {h: h0_iv, t: IV(x0[0], x0[0]), q0: IV(x0[1], x0[1]),
            q: IV(x0[2], x0[2]), mu: IV(x0[3], x0[3])}
    return [iev(f, subs) for f in b["F"]]


def krawczyk(regime, h0, x0, radius, h_iv=None, Y=None, J0=None):
    """严格 Krawczyk 包含检验。

    参数
      h0: 中心 h（Fraction 或 float）；x0: 有理中心 list[Fraction]；
      radius: list[Fraction/number] 各变量盒半径；h_iv: h 区间（None 退化点）；
      Y: 预给精确逆（list[list[Fraction]]）；J0: 预给精确 Jacobian。

    返回 dict：inclusion, contraction, widths, K, X, g0, det, exact_inv=True。
    """
    if not isinstance(h0, F):
        h0 = F(h0)
    if h_iv is None:
        h_iv = IV(h0, h0)
    if J0 is None:
        J0 = exact_J(regime, h0, x0)
    if Y is None:
        Y, det = exact_inv(J0)
    else:
        det = None

    b = build(regime)
    g0 = residual(regime, h0, x0)  # list[IV]（点）

    # 中心 c = x0 − Y G(x0)（Fraction 点）
    c = []
    for i in range(4):
        s = x0[i]
        for j in range(4):
            s = s - Y[i][j] * g0[j].lo
        c.append(s)

    X = [IV(x0[k] - F(radius[k]), x0[k] + F(radius[k])) for k in range(4)]
    t, q0, q, mu = kkt_mu.t, kkt_mu.q0, kkt_mu.q, kkt_mu.mu
    subs = {h: h_iv, t: X[0], q0: X[1], q: X[2], mu: X[3]}

    Jsym = [[f.diff(v) for v in XV] for f in b["F"]]
    Jiv = [[iev(Jsym[i][j], subs) for j in range(4)] for i in range(4)]

    K, widths, in_box = [], [], []
    for i in range(4):
        Ci = []
        for k in range(4):
            acc = IV(F(1 if i == k else 0), F(1 if i == k else 0))
            for j in range(4):
                acc = acc - Y[i][j] * Jiv[j][k]
            Ci.append(acc)
        Ki = IV(c[i], c[i])
        for k in range(4):
            d = X[k] - IV(x0[k], x0[k])
            Ki = Ki + Ci[k] * d
        K.append(Ki)
        widths.append(Ki.width())
        in_box.append(X[i].strictly_contains(Ki))
    ok = all(in_box)
    contract = [float(widths[k] / X[k].width()) for k in range(4)]
    return dict(inclusion=bool(ok), in_box=in_box, contraction=contract,
                widths=[float(w) for w in widths],
                K=[[str(K[i].lo), str(K[i].hi)] for i in range(4)],
                X=[[str(X[i].lo), str(X[i].hi)] for i in range(4)],
                g0=[[str(g.lo), str(g.hi)] for g in g0],
                det=str(det) if det is not None else None,
                exact_inv=True)
