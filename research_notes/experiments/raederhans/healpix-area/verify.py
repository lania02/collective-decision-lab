"""Integer interval proof of the finite HEALPix comparisons in PROOF.md.

Python 3.10+, no dependencies, files, optimizer, or floating-point decisions.
The analytic estimates cover all N >= 64, and the main maximum already
follows analytically for N >= 4.
"""
from functools import lru_cache
from math import isqrt

S = 10**28


def require(condition, event):
    if not condition:
        raise ArithmeticError(event)


class I:
    """Closed interval [lo/S, hi/S]. Use rat() for exact input fractions."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        require(type(lo) is int and type(hi) is int and lo <= hi, "bad interval")
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, y):
        return I(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        v = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(v)//S, -(-max(v)//S))

    def __truediv__(self, y):
        require(y.lo > 0, "nonpositive divisor")
        return self * I(S*S//y.hi, -(-S*S//y.lo))

    def scale(self, n, d=1):
        require(n >= 0 and d > 0, "bad scale")
        return I(self.lo*n//d, -(-self.hi*n//d))

    def root(self):
        require(self.lo >= 0, "negative radicand")
        return I(isqrt(self.lo*S), isqrt(self.hi*S)+1)

    def __abs__(self):
        return I(max(0, self.lo, -self.hi), max(-self.lo, self.hi))


def rat(n, d=1):
    require(d > 0, "bad rational denominator")
    return I(n*S//d, -(-n*S//d))


ONE = rat(1)
PCT = rat(1, 100)


def series(x, kind):
    """Hull of two consecutive alternating partial sums, 0 <= x <= 1."""
    require(0 <= x.lo <= x.hi <= S, ("Taylor range", kind))
    if kind == "atan":
        require(2*x.hi <= S, "atan range")
    term = ONE if kind == "cos" else x
    total = term
    xx = x*x
    for k in range(1, 41):
        if kind == "atan":
            term = (term*xx).scale(2*k-1, 2*k+1)
        else:
            m = 2*k + int(kind == "sin")
            term = (term*xx).scale(1, m*(m-1))
        last = total - term if k % 2 else total + term
        if term.hi <= 2 or k == 40:
            return I(min(total.lo, last.lo), max(total.hi, last.hi))
        total = last


def atan(x):
    return series(x, "atan")


PI = atan(rat(1, 5)).scale(16) - atan(rat(1, 239)).scale(4)


@lru_cache(None)
def trig(p, q, kind="cos"):
    return series(PI.scale(p, q), kind)


def level(n, r):
    z = (ONE - rat(r*r, 3*n*n)) if r <= n else rat(2*(2*n-r), 3*n)
    return z, (ONE-z*z).root()


def representatives(n):
    """North through equator. Each key (ring,j) includes its reflections."""
    area = PI.scale(1, 3*n*n)
    for r in range(1, 2*n+1):
        t = min(n, r)
        ca, sa = trig(1, 4*t), trig(1, 4*t, "sin")
        z, c = level(n, r)
        x, y = c*ca, c*sa
        top, bottom = level(n, r-1), level(n, r+1)

        def triangle(vertex, cb, up):
            # L=(x,-y,z), R=(x,y,z). Third vertex has x-coordinate v*cb.
            w, v = vertex
            xx = v*cb
            numer = y*(x*w-z*xx)
            denom = ONE - y*y + x*xx + z*w
            return atan((numer if up else -numer)/denom).scale(2)

        for j in range((r+1)//2 if r <= n else 1):
            p = r-1-2*j
            ct = trig(p, 4*r*(r-1)) if 1 < r <= n else ONE
            cb = trig(p, 4*r*(r+1)) if r < n else ONE
            g = triangle(top, ct, True) + triangle(bottom, cb, False)
            if r <= n:
                mult = 8 if p == 0 else 16
            else:
                mult = 4*n if r == 2*n else 8*n
            yield (r, j), g/area - ONE, mult


def winner(values):
    key, best = max(values.items(), key=lambda pair: pair[1].lo)
    gap = best.lo - max(v.hi for k, v in values.items() if k != key)
    require(gap > 0, ("overlapping contenders", key))
    return key, gap


def pole_formula(n):
    if n == 1:
        v = ONE/(ONE + rat(10).root())
    else:
        m = 6*n*n
        s = rat(2).root()
        v = s/(s + rat((m-1)*(m-4)).root())
    return atan(v).scale(12*n*n)/PI


def check_size(n):
    cases = list(representatives(n))
    require(sum(m for k, e, m in cases) == 12*n*n, ("population", n))
    err = {k: e for k, e, m in cases}
    require(len(err) == len(cases), ("duplicate", n))
    pole = (1, 0)
    require(abs(ONE+err[pole]-pole_formula(n)).lo == 0, ("pole formula", n))
    if n == 1:
        eq = atan(rat(2)/(rat(3)+rat(10).root())).scale(12)/PI
        require(abs(ONE+err[2, 0]-eq).lo == 0, "equator formula")
    top, g1 = winner({k: abs(v) for k, v in err.items()})
    positive, g2 = winner(err)
    require(top == ((2, 0) if n == 1 else pole), ("absolute winner", n, top))
    require(positive == ((n+1, 0) if n <= 3 else (3, 0)), ("positive", n, positive))
    require(err[pole].hi < 0 < err[positive].lo, "sign")
    gaps = [g1, g2]
    if n == 1:
        require(set(err) - {pole} == {(2, 0)}, "sole remaining ring")
    else:
        second, g3 = winner({k: abs(v) for k, v in err.items() if k != pole})
        expected = (3, 0) if n == 2 else ((n, (n-1)//2) if n <= 21 else (3, 1))
        require(second == expected, ("off-pole winner", n, second))
        gaps.append(g3)
    over = {}
    for k, e, m in cases:
        t = abs(e)-PCT
        require(abs(t).lo > 0, ("1 percent", n, k))
        if t.lo > 0:
            over[k] = m
        gaps.append(abs(t).lo)
    if n >= 24:
        require(over == {pole: 8, (3, 1): 8}, ("tail", n))
        require(err[3, 1].hi < 0, ("runner-up sign", n))
    else:
        require(sum(over.values()) != 16, ("earlier count", n))
    if n == 2:
        require(err[pole].hi < rat(-56, 1000).lo and
                max(abs(v).hi for k, v in err.items() if k != pole) < rat(53, 1000).lo,
                "N=2 gap")
    if n == 3:
        require(err[pole].hi < rat(-81, 1000).lo and
                max(abs(v).hi for k, v in err.items() if k != pole) < rat(59, 1000).lo,
                "N=3 gap")
    return len(cases), min(gaps), sum(over.values())


def check_constants():
    # Endpoint values of the limiting polar profile for r=3 and 4.
    for r, lo, hi in [(3, 538, 539), (4, 500, 501)]:
        sinc = trig(1, 4*r, "sin").scale(4*r)/PI
        span = trig(r-1, 4*r*(r+1)).scale(r+1) - trig(1, 4*r).scale(r-1)
        value = sinc*span.scale(1, 2)-ONE
        require(rat(lo, 100000).hi < value.lo <= value.hi < rat(hi, 100000).lo,
                ("profile", r))
    mid = ONE-trig(1, 12, "sin").scale(12)/PI
    require(rat(1138, 100000).hi < mid.lo <= mid.hi < rat(1139, 100000).lo,
            "third ring center")
    require(rat(31415, 10000).hi < PI.lo < PI.hi < rat(31416, 10000).lo, "pi")
    # Rational margins in Sections 4-6, evaluated at the worst endpoint.
    den = 6*64**2-2
    for k, d, units in [(10, 2400, 453), (64, 6600, 411), (64, 1536, 910)]:
        require((PI*PI).scale(1, d).hi + rat(k, den).hi < rat(units, 100000).lo,
                ("analytic tail", d))


if __name__ == "__main__":
    check_constants()
    results = [check_size(n) for n in range(1, 64)]
    count = sum(row[0] for row in results)
    gap = min(row[1] for row in results)
    print(f"PASS N=1..63, {count} symmetry classes, {sum(12*n*n for n in range(1,64))} pixels")
    print(f"Smallest certified comparison gap >= {gap}/{S}")
    print("Counts above 1% for N=1..23:", [row[2] for row in results[:23]])
    print("N=24..63: only (1,0) and (3,1), 8 pixels each.")
