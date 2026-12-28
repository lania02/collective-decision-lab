"""Exact extremum locations and floating-point evaluation. No dependencies.

Rings are one-based from the north. For r <= N or r >= 3*N, j is
zero-based inside a quadrant. On the other rings longitude is immaterial.
"""
from math import atan, atan2, cos, fsum, pi, sin, sqrt, tan
from argparse import ArgumentParser


def check_n(n):
    if type(n) is not int or n < 1:
        raise ValueError("N must be a positive integer")


def maximum(n):
    """Maximum absolute relative area error of the four-corner approximation."""
    check_n(n)
    if n == 1:
        return 12/pi*atan(2/(3+sqrt(10))) - 1
    q = 1/(6*n*n)
    v = sqrt(2)*q
    return 1 - (2/pi)*(atan2(v, sqrt((1-q)*(1-4*q))+v)/q)


def area_error(n, r, j=0):
    """Signed G/A - 1. For large N use maximum() for the absolute extremum."""
    check_n(n)
    if type(r) is not int or not 1 <= r < 4*n:
        raise ValueError("ring must be an integer in 1..4*N-1")
    r = min(r, 4*n-r)
    if type(j) is not int or not 0 <= j < min(r, n):
        raise ValueError("index outside quadrant")
    if r == 1:
        return -maximum(n) if n > 1 else -maximum(1)/2
    if r < n:
        w = pi/(2*r)

        def wedges(s, k):
            b = sqrt((6*n*n-r*r)*(6*n*n-s*s))
            return [2*atan2(r*s*sin(t), b+r*s*cos(t))
                    for t in (w*k/s, w*(s-k)/s)]
        g = fsum(wedges(r+1, j+1)+[-a for a in wedges(r-1, j)])
    else:
        a, b = pi/(4*n), 2/(3*n)
        z = (2*n-r)*b
        v = z+b
        offset = 0
        if r == n:
            v -= 1/(3*n*n)
            offset = a*(2*j/(n-1)-1)

        def arc(t, d):
            m = (z+t)/(1+z*t+sqrt((1-z*z)*(1-t*t)))
            return 2*atan(m*tan(d/2))
        g = fsum([arc(v, a+offset), arc(v, a-offset), -2*arc(z-b, a)])
    return g*(3*n*n/pi)-1


def profile(r, j):
    """Limiting signed error at a fixed polar ring and position."""
    if type(r) is not int or r < 1 or type(j) is not int or not 0 <= j < r:
        raise ValueError("require r >= 1, 0 <= j < r")
    if r == 1:
        return 2*sqrt(2)/pi - 1
    a = pi/(4*r)
    u = (2*j-r+1)*a
    return sin(a)/(2*a)*((r+1)*cos(u/(r+1))-(r-1)*cos(u/(r-1)))-1


def extrema(n):
    """Absolute and positive maxima, then absolute excluding pole-touching cells."""
    check_n(n)
    high = (n+1, 0) if n <= 3 else (3, 0)
    if n == 1:
        return high, high, high
    if n == 2:
        second = high
    elif n <= 21:
        second = (n, (n-1)//2)
    else:
        second = (3, 1)
    return (1, 0), high, second


def sweep(n):
    """Exhaust all rotation/reflection classes. For exploration, not a proof."""
    check_n(n)
    for r in range(1, n+1):
        for j in range((r+1)//2):
            yield r, j, (8 if 2*j == r-1 else 16), area_error(n, r, j)
    for r in range(n+1, 2*n+1):
        yield r, 0, (8*n if r < 2*n else 4*n), area_error(n, r)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("n", type=int, nargs="+", help="one or more Nside values")
    p.add_argument("--sweep", action="store_true", help="numeric scan of all classes, O(N^2)")
    opts = p.parse_args()
    for n in opts.n:
        worst, high, other = extrema(n)
        print(f"N={n}: max |G/A-1|={maximum(n):.12%} at {worst}, "
              f"max G/A-1={area_error(n,*high):.12%} at {high}, "
              f"off-pole max |G/A-1|={abs(area_error(n,*other)):.12%} at {other}")
        if opts.sweep:
            rows = list(sweep(n))
            if sum(t[2] for t in rows) != 12*n*n:
                raise ArithmeticError("incomplete grid")
            total = fsum(t[2]*t[3] for t in rows)/(12*n*n)
            mean = fsum(t[2]*abs(t[3]) for t in rows)/(12*n*n)
            above = sum(t[2] for t in rows if abs(t[3]) > .01)
            print(f"  {len(rows)} classes, {above} over 1%, "
                  f"mean |error| {mean:.10g}, mean signed error {total:.3g}")
