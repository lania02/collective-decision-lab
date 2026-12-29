# -*- coding: utf-8 -*-
"""R19 严格证书核心：安全 Fraction 区间算术 + 真参数化 Krawczyk + 混合分支符号。

约定（与 R8/R9/R12 一致）：
  h = κ - 1；变量 x=(t,q0,q,μ)（pair-I/II、I_div）或 (t,q0,q)（mixed3）。
  所有进入结论的算术均为 Fraction / sympy 精确有理数；float 仅出现在 build 脚本
  的候选根定位，不进入 verify 脚本的判定。

与旧 ivutil 的差异：
  - 本地实现 IV.__pow__，偶次幂跨零时返回 [0, max(|lo|,|hi|)^n]（旧实现漏 0）；
  - 所有区间求值采用中心中值形式（一阶 Taylor 区间包络），并支持除法。
"""
from __future__ import annotations

import os
import sys
import time
from fractions import Fraction as F

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
for p in (R8, R9):
    if p not in sys.path:
        sys.path.insert(0, p)

import kkt_mu  # noqa: E402
import rigid  # noqa: E402
import policy_E as pe  # noqa: E402


# ---------------------------------------------------------------------------
# 安全区间算术（Fraction 端点）
# ---------------------------------------------------------------------------
class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo = lo if isinstance(lo, F) else F(lo)
        self.hi = hi if isinstance(hi, F) else F(hi)
        if self.lo > self.hi:
            raise ValueError(f"empty interval [{lo},{hi}]")

    @staticmethod
    def c(x):
        return x if isinstance(x, IV) else IV(x, x)

    def __add__(self, o):
        o = IV.c(o)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __radd__(self, o):
        return self.__add__(o)

    def __sub__(self, o):
        o = IV.c(o)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __rsub__(self, o):
        return IV.c(o) - self

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, o):
        o = IV.c(o)
        pts = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IV(min(pts), max(pts))

    def __rmul__(self, o):
        return self.__mul__(o)

    def __truediv__(self, o):
        o = IV.c(o)
        if o.lo <= 0 <= o.hi:
            raise ZeroDivisionError("interval division by interval containing 0")
        pts = (self.lo / o.lo, self.lo / o.hi, self.hi / o.lo, self.hi / o.hi)
        return IV(min(pts), max(pts))

    def __rtruediv__(self, o):
        return IV.c(o) / self

    def __pow__(self, n):
        n = int(n)
        if n < 0:
            raise ValueError("negative pow unsupported")
        if n == 0:
            return IV(1, 1)
        if n % 2 == 0:
            if self.lo >= 0:
                return IV(self.lo ** n, self.hi ** n)
            if self.hi <= 0:
                return IV(self.hi ** n, self.lo ** n)
            a = max(-self.lo, self.hi)
            return IV(0, a ** n)
        return IV(self.lo ** n, self.hi ** n)

    def contains(self, o):
        o = IV.c(o)
        return self.lo <= o.lo and o.hi <= self.hi

    def strictly_contains(self, o):
        o = IV.c(o)
        return self.lo < o.lo and o.hi < self.hi

    def width(self):
        return self.hi - self.lo

    def mid(self):
        return (self.lo + self.hi) / 2

    def __repr__(self):
        return f"[{self.lo}, {self.hi}]"


def iev(expr, subs):
    """递归区间求值；仅支持 + - * 整数次幂。"""
    if expr in subs:
        v = subs[expr]
        return v if isinstance(v, IV) else IV(v, v)
    if isinstance(expr, (sp.Integer, sp.Rational, sp.Number)):
        return IV(F(int(expr.p), int(expr.q)), F(int(expr.p), int(expr.q)))
    if isinstance(expr, sp.Symbol):
        raise KeyError(f"unbound symbol {expr}")
    if isinstance(expr, sp.Add):
        r = IV(0, 0)
        for a in expr.args:
            r = r + iev(a, subs)
        return r
    if isinstance(expr, sp.Mul):
        r = IV(1, 1)
        for a in expr.args:
            r = r * iev(a, subs)
        return r
    if isinstance(expr, sp.Pow):
        return iev(expr.base, subs) ** int(expr.exp)
    raise TypeError(f"node {type(expr)}: {expr}")


def frac_rat(e):
    if e.is_Rational:
        return F(int(e.p), int(e.q))
    e2 = sp.cancel(e)
    if e2.is_Rational:
        return F(int(e2.p), int(e2.q))
    raise ValueError(f"non-rational expr: {e}")


def sym_rat(x):
    x = x if isinstance(x, F) else F(x)
    return sp.Rational(x.numerator, x.denominator)


# ---------------------------------------------------------------------------
# 符号系统
# ---------------------------------------------------------------------------
h, t, q0, q, mu = kkt_mu.h, kkt_mu.t, kkt_mu.q0, kkt_mu.q, kkt_mu.mu
al, be = sp.symbols("al be", real=True)

# 四类紧策略多项式（由 policy_E 精确展开后取代表）
_D = {(d, r): sp.expand(e) for d, r, e in pe.all_E()}
_KEYS = (
    ((0, 1), (0, 2, 1, 0)),
    ((0, 1), (3, 2, 1, 0)),
    ((0, 1), (3, 2, 1, 1)),
    ((0, 1), (0, 2, 1, 1)),
)
P0, P1, P2, P3 = (_D[k] for k in _KEYS)
X = sp.expand(P1 - P0)
Y = sp.expand(P2 - P0)

# 混合分支权重：∇P0 + α∇X + β∇Y = 0 的 Cramer 公式
_tvars = (t, q0, q)
_Xt, _X0 = sp.expand(sp.diff(X, t)), sp.expand(sp.diff(X, q0))
_Yt, _Y0 = sp.expand(sp.diff(Y, t)), sp.expand(sp.diff(Y, q0))
_Pt, _Pq0 = sp.expand(sp.diff(P0, t)), sp.expand(sp.diff(P0, q0))
ALPHA_DEN = sp.expand(_Xt * _Y0 - _Yt * _X0)
ALPHA_NUM = sp.expand(-_Pt * _Y0 + _Yt * _Pq0)
BETA_NUM = sp.expand(-_Xt * _Pq0 + _X0 * _Pt)

_SYS = {}


def system(name):
    """返回 (变量表, F 方程列表)。"""
    if name in _SYS:
        return _SYS[name]
    if name in ("I", "II"):
        b = kkt_mu.build(name)
        vs, Fs = list(kkt_mu.XV), list(b["F"])
    elif name == "I_div":
        b = kkt_mu.build("I")
        vs = list(kkt_mu.XV)
        Fs = list(b["F"])
        Fs[2] = sp.expand(sp.cancel(Fs[2] / q))
    elif name == "mixed3":
        vs = [t, q0, q]
        g0 = sp.Matrix([sp.diff(P0, v) for v in vs])
        gX = sp.Matrix([sp.diff(X, v) for v in vs])
        gY = sp.Matrix([sp.diff(Y, v) for v in vs])
        D = sp.expand((gX.cross(gY)).dot(g0))
        Fs = [X, Y, D]
    else:
        raise ValueError(name)
    Fs = [sp.expand(f) for f in Fs]
    _SYS[name] = (vs, Fs)
    return _SYS[name]


_J = {}


def jac_exprs(name):
    if name not in _J:
        vs, Fs = system(name)
        _J[name] = [[sp.expand(sp.diff(f, v)) for v in vs] for f in Fs]
    return _J[name]


_DERIV = {}


def deriv(expr, var):
    key = (expr, var)
    r = _DERIV.get(key)
    if r is None:
        r = sp.expand(sp.diff(expr, var))
        _DERIV[key] = r
    return r


def point_value(expr, point_sym):
    return frac_rat(expr.subs(point_sym))


def point_maps(hv, x0):
    """返回 (sympy Rational 点字典, Fraction 点字典)。"""
    p_sym = {h: sym_rat(hv)}
    p_f = {h: F(hv)}
    for v, val in zip(_current_vars(), x0):
        p_sym[v] = sym_rat(val)
        p_f[v] = F(val)
    return p_sym, p_f


_VARS_HINT = None


def _current_vars():
    # 通用 4 变量安全：调用方若已选系统，应以 system 的 vs 为准；
    # point_maps 只在 system 变量集上使用。
    return (t, q0, q, mu)


def make_point_maps(vs, hv, x0):
    p_sym = {h: sym_rat(hv)}
    p_f = {h: F(hv)}
    for v, val in zip(vs, x0):
        p_sym[v] = sym_rat(val)
        p_f[v] = F(val)
    return p_sym, p_f


def centered_form(expr, point_sym, point_f, box_subs):
    """中心中值形式：f(p) + Σ ∂f/∂v(box) (I_v - p_v)。"""
    acc = IV(point_value(expr, point_sym), point_value(expr, point_sym))
    for var, iv in box_subs.items():
        if iv.lo == iv.hi:
            continue
        pv = point_f[var]
        g = iev(deriv(expr, var), box_subs)
        acc = acc + g * (iv - IV(pv, pv))
    return acc


def scalar_poly_iv(expr_h, var, center, lo, hi):
    """一元 h 多项式在 [lo,hi] 上的紧区间（按中心 δ 的偶/奇幂展开）。"""
    c_sym = sym_rat(center)
    coeffs = []
    poly = sp.Poly(expr_h, var)
    d = poly.degree()
    for k in range(d + 1):
        ck = sp.diff(expr_h, var, k).subs({var: c_sym}) / sp.factorial(k)
        coeffs.append(frac_rat(ck))
    delta = IV(lo - center, hi - center)
    acc = IV(0, 0)
    for k, ck in enumerate(coeffs):
        if k == 0:
            acc = acc + IV(ck, ck)
        else:
            acc = acc + IV(ck, ck) * (delta ** k)
    return acc


def exact_J0(name, h0, x0):
    vs, _ = system(name)
    p_sym, _ = make_point_maps(vs, h0, x0)
    J = jac_exprs(name)
    return [[point_value(J[i][j], p_sym) for j in range(len(vs))]
            for i in range(len(vs))]


def param_krawczyk(name, hl, hu, h0, x0, radius, endpoints=False):
    """真参数化 Krawczyk：对任意 h∈[hl,hu]，x(h)∈X 存在唯一零点。

    返回 dict（Fraction/IV 对象；调用方转 JSON）。
    """
    t_start = time.time()
    vs, Fs = system(name)
    n = len(vs)
    hl, hu, h0 = F(hl), F(hu), F(h0)
    x0 = [F(v) for v in x0]
    radius = [F(r) for r in radius]
    if not (hl <= h0 <= hu):
        raise ValueError("h0 not in [hl,hu]")
    if len(x0) != n or len(radius) != n:
        raise ValueError("dimension mismatch")

    p_sym, p_f = make_point_maps(vs, h0, x0)
    J0 = exact_J0(name, h0, x0)
    Y, det = rigid.exact_inv(J0)
    Jexpr = jac_exprs(name)

    # c = x0 - Y F(x0,h)，按标量 h 多项式求紧区间（保留 Y 行内各分量相消）
    subs_x = {v: sym_rat(val) for v, val in zip(vs, x0)}
    c = []
    for i in range(n):
        expr_i = sp.expand(sum(Y[i][j] * Fs[j] for j in range(n)).subs(subs_x))
        ri = scalar_poly_iv(expr_i, h, h0, hl, hu)
        c.append(IV(x0[i], x0[i]) - ri)

    Xiv = [IV(x0[k] - radius[k], x0[k] + radius[k]) for k in range(n)]
    box_subs = {h: IV(hl, hu)}
    for v, xv in zip(vs, Xiv):
        box_subs[v] = xv

    Jiv = [[centered_form(Jexpr[i][j], p_sym, p_f, box_subs)
            for j in range(n)] for i in range(n)]

    C = []
    K = []
    for i in range(n):
        Ci = []
        for k in range(n):
            acc = IV(1 if i == k else 0, 1 if i == k else 0)
            for j in range(n):
                acc = acc - Y[i][j] * Jiv[j][k]
            Ci.append(acc)
        C.append(Ci)
        Ki = c[i]
        for k in range(n):
            Ki = Ki + Ci[k] * (Xiv[k] - IV(x0[k], x0[k]))
        K.append(Ki)
    in_box = [Xiv[i].strictly_contains(K[i]) for i in range(n)]
    # 无穷范数收缩率（sup |I-YJ| 行和）
    row_sums = [sum(max(abs(C[i][j].lo), abs(C[i][j].hi)) for j in range(n))
                for i in range(n)]
    contraction = max(row_sums)

    out = dict(
        name=name, hl=hl, hu=hu, h0=h0,
        x0=list(x0), radius=list(radius), det=det,
        in_box=in_box,
        inclusion=bool(all(in_box) and contraction < 1),
        contraction=contraction, contraction_float=float(contraction),
        K=K, X=Xiv, secs=time.time() - t_start,
    )

    if endpoints:
        endK = {}
        end_in = {}
        for tag, hv in (("lo", hl), ("hi", hu)):
            pe_sym, pe_f = make_point_maps(vs, hv, x0)
            xe = {h: IV(hv, hv)}
            for v, val in zip(vs, x0):
                xe[v] = IV(val, val)
            ge = [point_value(f, pe_sym) for f in Fs]
            ce = []
            for i in range(n):
                acc = IV(x0[i], x0[i])
                for j in range(n):
                    acc = acc - Y[i][j] * IV(ge[j], ge[j])
                ce.append(acc)
            be = {h: IV(hv, hv)}
            for v, xv in zip(vs, Xiv):
                be[v] = xv
            Je = [[centered_form(Jexpr[i][j], pe_sym, pe_f, be)
                   for j in range(n)] for i in range(n)]
            Ke = []
            for i in range(n):
                Ki = ce[i]
                for k in range(n):
                    acc = IV(1 if i == k else 0, 1 if i == k else 0)
                    for j in range(n):
                        acc = acc - Y[i][j] * Je[j][k]
                    Ki = Ki + acc * (Xiv[k] - IV(x0[k], x0[k]))
                Ke.append(Ki)
            endK[tag] = Ke
            end_in[tag] = [Xiv[i].contains(Ke[i]) for i in range(n)]
        out["endK"] = endK
        out["end_in"] = end_in
    return out


def eval_poly_box(expr, vs, point_h, point_x, h_iv, x_box):
    """在点中心 (point_h, point_x) 与盒 h_iv, x_box 上做中心型区间求值。"""
    p_sym, p_f = make_point_maps(vs, point_h, point_x)
    box = {h: h_iv}
    for v, iv in zip(vs, x_box):
        box[v] = iv
    return centered_form(expr, p_sym, p_f, box)


def alpha_beta_box(vs, point_h, point_x, h_iv, x_box):
    """在盒上求 α,β 区间；要求 ALPHA_DEN 严格同号。返回 (al_iv, be_iv, den_iv)。"""
    if vs != [t, q0, q]:
        raise ValueError("alpha_beta_box requires mixed3 variables")
    p_sym, p_f = make_point_maps(vs, point_h, point_x)
    box = {h: h_iv, t: x_box[0], q0: x_box[1], q: x_box[2]}
    den = centered_form(ALPHA_DEN, p_sym, p_f, box)
    if not (den.lo > 0 or den.hi < 0):
        return None, None, den
    na = centered_form(ALPHA_NUM, p_sym, p_f, box)
    nb = centered_form(BETA_NUM, p_sym, p_f, box)
    return na / den, nb / den, den


# ---------------------------------------------------------------------------
# q=0 面与 Bernstein 精确检查
# ---------------------------------------------------------------------------
def face_data():
    """返回 (t*, μ*, F3 在 q=0 面的 q0 多项式，已 cancel)。"""
    vs, Fs = system("I")
    tstar = (4 * h - 3) / (6 * h - 5)
    mustar = -2 * (36 * h ** 4 - 48 * h ** 3 - 27 * h ** 2 + 63 * h - 23) / (
        (h - 1) * (6 * h - 5) ** 2)
    F3face = sp.cancel(Fs[3].subs({q: 0, t: tstar, mu: mustar}))
    return tstar, mustar, sp.expand(sp.cancel(F3face))


def power_to_bernstein(expr, var, a, b):
    """幂基多项式 -> 区间 [a,b] 上的 Bernstein 控制系数（精确 Fraction 列表）。"""
    a, b = F(a), F(b)
    p = sp.Poly(sp.expand(sp.cancel(expr)), var)
    n = p.degree()
    coeffs = [frac_rat(p.coeff_monomial(var ** i)) for i in range(n + 1)]
    aa, dd = sym_rat(a), sym_rat(b - a)
    d = []
    for j in range(n + 1):
        dj = sum(sym_rat(coeffs[i]) * sp.binomial(i, j) * aa ** (i - j) * dd ** j
                 for i in range(j, n + 1))
        d.append(frac_rat(dj))
    bs = []
    for k in range(n + 1):
        bk = sum(sym_rat(d[j]) * sp.Rational(int(sp.binomial(k, j)), int(sp.binomial(n, j)))
                 for j in range(k + 1))
        bs.append(frac_rat(bk))
    return bs


def _bernstein_split(bs):
    n = len(bs) - 1
    pts = list(bs)
    left = [pts[0]]
    right = [pts[-1]]
    for _ in range(n):
        pts = [(pts[i] + pts[i + 1]) / 2 for i in range(len(pts) - 1)]
        left.append(pts[0])
        right.append(pts[-1])
    return left, right


def bernstein_negative_cover(expr, var, a, b, max_depth=18):
    """递归 Bernstein 细分，证明 expr<0 于整个 [a,b]。

    返回 dict：all_negative, n_leaves, max_control, leaves（区间+max控制点）。
    每个叶：若控制系数全 <0，则多项式在叶区间严格 <0。
    """
    a, b = F(a), F(b)
    queue = [(a, b, power_to_bernstein(expr, var, a, b), 0)]
    leaves = []
    max_control = None
    while queue:
        lo, hi, bs, depth = queue.pop()
        if all(x < 0 for x in bs):
            m = max(bs)
            if max_control is None or m > max_control:
                max_control = m
            leaves.append((lo, hi, m))
            continue
        if depth >= max_depth:
            return dict(all_negative=False, n_leaves=len(leaves),
                        max_control=str(max_control) if max_control is not None else None,
                        failed_interval=[str(lo), str(hi)], failed_bs=[str(x) for x in bs],
                        leaves=None)
        left, right = _bernstein_split(bs)
        mid = (lo + hi) / 2
        queue.append((mid, hi, right, depth + 1))
        queue.append((lo, mid, left, depth + 1))
    leaves.sort(key=lambda z: z[0])
    return dict(all_negative=True, n_leaves=len(leaves),
                max_control=str(max_control),
                max_control_float=float(max_control),
                leaves=[[str(lo), str(hi), str(m)] for lo, hi, m in leaves])


# ---------------------------------------------------------------------------
# JSON 序列化小工具
# ---------------------------------------------------------------------------
def iv_json(iv):
    return [str(iv.lo), str(iv.hi)]


def krawczyk_json(res):
    d = dict(
        name=res["name"], hl=str(res["hl"]), hu=str(res["hu"]), h0=str(res["h0"]),
        x0=[str(v) for v in res["x0"]], radius=[str(r) for r in res["radius"]],
        det=str(res["det"]), in_box=list(res["in_box"]),
        inclusion=bool(res["inclusion"]),
        contraction=str(res["contraction"]),
        contraction_float=res["contraction_float"],
        K=[iv_json(k) for k in res["K"]],
        X=[iv_json(x) for x in res["X"]],
        secs=res["secs"],
    )
    if "endK" in res:
        d["endK"] = {tag: [iv_json(k) for k in res["endK"][tag]]
                     for tag in ("lo", "hi")}
        d["end_in"] = res["end_in"]
    return d