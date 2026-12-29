# -*- coding: utf-8 -*-
"""platform_end 公共工具：精确多项式（Fraction, 三次以内）、h* 代数根、Sturm 根计数、区间最小值判定。

多项式表示：(c0,c1,c2,c3)，p(h)=c0+c1 h+c2 h^2+c3 h^3，系数 Fraction。
复用同目录只读脚本 seq_platform_cont.py 的 min_on / _sgn_q（不改动它）。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.dirname(HERE))  # 上级 round5（seq_platform_cont.py 只读参考）
import seq_platform_cont as spc  # noqa: E402  (只读参考，复用其精确判定)

# ---------------------------------------------------------------------------
# 常数 h*：2 h^3 - h^2 - 2/27 = 0 的唯一实根
# ---------------------------------------------------------------------------
H_SYM = sp.Symbol("h")
H_POLY = sp.Poly(2 * H_SYM**3 - H_SYM**2 - sp.Rational(2, 27), H_SYM)
H_STAR_FLOAT = float(sp.nroots(H_POLY.as_expr())[0])
H_STAR_DEC = "0.6021479774529241"  # 20 位小数（sympy nroots 复核）
H_STAR = F(H_STAR_DEC)  # 有理近似端点（仅用于网格/输出；符号结论不依赖它）
LO = F(1, 2)
MID = F(3, 5)
HI_SCAN = F(31, 50)  # 0.62，覆盖 h* 的扫描右端点
# h* 的有理隔离区间（nroots 复核：0.602147977…）
H_STAR_LO = F(6021, 10000)
H_STAR_HI = F(6022, 10000)
FIVE_EIGHTH = F(5, 8)

# ψ 相对平台 2h−1 的差多项式：gψ(h) = 2/81 + h^2(1−2h)/3 = 2/81 + h^2/3 − 2h^3/3
G_PSI = (F(2, 81), F(0), F(1, 3), F(-2, 3))


def poly_eval(p, x):
    s = F(0)
    for c in reversed(p):
        s = s * x + c
    return s


def poly_add(a, b):
    n = max(len(a), len(b))
    a = list(a) + [F(0)] * (n - len(a))
    b = list(b) + [F(0)] * (n - len(b))
    return tuple(a[i] + b[i] for i in range(n))


def poly_sub(a, b):
    n = max(len(a), len(b))
    a = list(a) + [F(0)] * (n - len(a))
    b = list(b) + [F(0)] * (n - len(b))
    return tuple(a[i] - b[i] for i in range(n))


def poly_trim(p):
    p = list(p)
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return tuple(p)


def sturm_count(poly, lo, hi):
    """sympy 精确实根计数（开区间 (lo,hi)，Rational）。返回根数。"""
    expr = sum(sp.Rational(str(c)) * H_SYM**i for i, c in enumerate(poly))
    return int(sp.Poly(expr, H_SYM).count_roots(sp.Rational(str(lo)), sp.Rational(str(hi))))


def min_on_exact(poly, lo, hi):
    """三次多项式在 [lo,hi] 上的精确最小值，返回 (A,B,D) 表示 A+B√D（复用 spc.min_on）。"""
    return spc.min_on(poly, lo, hi)


def sign_min(poly, lo, hi):
    """区间最小值符号：+1 / 0 / −1。"""
    mn = min_on_exact(poly, lo, hi)
    return spc._sgn_q(mn[0], mn[1], mn[2])


def verify_h_star():
    """核验 h*：判别式 <0（唯一实根）、落在 (3/5,31/50)、gψ 在该处取 0。"""
    disc = sp.discriminant(H_POLY.as_expr())
    roots = sp.nroots(H_POLY.as_expr())
    real = [r for r in roots if abs(sp.im(r)) < 1e-12]
    assert len(real) == 1, f"实根数 {len(real)}"
    r = real[0]
    assert sp.Rational(3, 5) < r < sp.Rational(31, 50)
    assert sp.Rational(str(H_STAR_LO)) < r < sp.Rational(str(H_STAR_HI))
    g_expr = sum(sp.Rational(str(c)) * H_SYM**i for i, c in enumerate(G_PSI))
    assert sp.simplify(3 * g_expr + H_POLY.as_expr()) == 0, "gψ 与定义多项式不成比例"
    return {
        "defining_poly": "2*h^3 - h^2 - 2/27 = 0",
        "discriminant": str(disc),
        "n_real_roots": len(real),
        "h_star_dec": H_STAR_DEC,
        "h_star_float": H_STAR_FLOAT,
        "in_interval": "[3/5, 31/50]",
        "g_psi_root": "gψ(h*)=0；gψ = 2/81 + h²/3 − 2h³/3 = −(1/3)(2h³−h²−2/27)",
    }


if __name__ == "__main__":
    import json
    print(json.dumps(verify_h_star(), indent=1, ensure_ascii=False))
