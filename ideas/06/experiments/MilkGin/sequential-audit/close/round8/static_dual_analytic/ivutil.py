# -*- coding: utf-8 -*-
"""严格有理数区间算术（Fraction 端点，仅 + - * 整数次幂，适合多项式区间扩张）。"""
from fractions import Fraction as F


class IV:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo = F(lo) if not isinstance(lo, F) else lo
        self.hi = F(hi) if not isinstance(hi, F) else hi
        if self.lo > self.hi:
            raise ValueError(f"empty interval {lo},{hi}")

    @staticmethod
    def c(x):
        if isinstance(x, IV):
            return x
        return IV(x, x)

    def __add__(self, o):
        o = IV.c(o)
        return IV(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o):
        o = IV.c(o)
        return IV(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __mul__(self, o):
        o = IV.c(o)
        pts = [self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi]
        return IV(min(pts), max(pts))

    def __rmul__(self, o):
        return self.__mul__(o)

    def __radd__(self, o):
        return self.__add__(o)

    def __rsub__(self, o):
        return IV.c(o) - self

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative pow unsupported")
        if n == 0:
            return IV(1, 1)
        # 幂函数在区间上单调；偶次幂在跨零时必须包含最小值 0。
        vals = [self.lo ** n, self.hi ** n]
        if n % 2 == 0 and self.lo <= 0 <= self.hi:
            vals.append(F(0))
        return IV(min(vals), max(vals))

    def contains(self, o):
        o = IV.c(o)
        return self.lo <= o.lo and o.hi <= self.hi

    def strictly_contains(self, o):
        o = IV.c(o)
        return self.lo < o.lo and o.hi < self.hi

    def width(self):
        return self.hi - self.lo

    def center(self):
        return (self.lo + self.hi) / 2

    def __repr__(self):
        return f"[{self.lo}, {self.hi}]"


def iev(expr, subs):
    """递归求值 sympy 多项式 expr，subs: symbol -> IV/Fraction/number。"""
    from sympy import Symbol, Number, Add, Mul, Pow, Rational, Integer
    if expr in subs:
        v = subs[expr]
        return v if isinstance(v, IV) else IV(v, v)
    if isinstance(expr, (Number, Rational, Integer)):
        return IV(expr.p, expr.p) if expr.q == 1 else IV(F(expr.p, expr.q), F(expr.p, expr.q))
    if isinstance(expr, Symbol):
        raise KeyError(f"unbound symbol {expr}")
    if isinstance(expr, Add):
        r = IV(0, 0)
        for a in expr.args:
            r = r + iev(a, subs)
        return r
    if isinstance(expr, Mul):
        r = IV(1, 1)
        for a in expr.args:
            r = r * iev(a, subs)
        return r
    if isinstance(expr, Pow):
        base = iev(expr.base, subs)
        return base ** int(expr.exp)
    raise TypeError(f"node {type(expr)}: {expr}")
