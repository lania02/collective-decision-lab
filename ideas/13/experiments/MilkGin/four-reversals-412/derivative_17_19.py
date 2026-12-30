"""Strict critical-shock gap enclosures at right ties for n = 17, 18, 19.

Extends the method of PR #7 tie/finite.py (which covers 9 <= n <= 18) by
one scale using the newly generated pivot19/f19.json.  All coefficients and
interval endpoints are checked with exact integer/rational arithmetic; the
Decimal bisection only proposes a small bracket.

Run with assertions on:

    python -I -B derivative_17_19.py
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from pathlib import Path
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
PRECISION = 10**15
FILES = {
    17: ("m17.json", "42d5f4267956725de75bdac9a99e5f999149ae182796a9bacdd9b8b64f334d25"),
    18: ("f18.json", "1d9f2d2ed1baea71556b26ae43a5941497d057e8368989b55e190f5c60925039"),
    19: ("pivot19/f19.json", "c12dec87f7d039bb0b32cdac75fc46619079f3ae69f7a752d5999d158e3aa843"),
}


def value(row, x):
    a = 0
    for w in reversed(row):
        a = a * x + w
    return a


def bracket(a, b):
    """Propose a bracket of width 1/10^15; endpoints checked below."""
    with localcontext() as ctx:
        ctx.prec = 160
        lo, hi = PRECISION // 2, PRECISION
        while hi - lo > 1:
            mid = (lo + hi) // 2
            p = Decimal(mid) / PRECISION
            if value(a, p) < value(b, p):
                lo = mid
            else:
                hi = mid
    return lo, hi


def evaluate(row, k):
    """Exact numerator of R at k/PRECISION and conditional mean triggers."""
    mass = deriv = 0
    for i, v in enumerate(reversed(row)):
        power = v * PRECISION**i
        mass = k * mass + power
        deriv = k * deriv + (len(row) - 1 - i) * power
    assert mass > 0
    return mass, (len(row) - 1 - F(deriv, mass)) * F(PRECISION - k, PRECISION)


def t_bounds(p):
    q = 1 - p
    lo = sum(q**j / j for j in range(1, 49))
    return lo, lo + q**49 / (49 * p)


def display(lo, hi, digits):
    scale = 10**digits
    a = int(lo * scale)
    assert a < lo * scale < hi * scale < a + 1
    return f"{a // scale}.{a % scale:0{digits}}"


def test(n):
    name, digest = FILES[n]
    path = HERE / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    a, b = json.loads(path.read_text())
    assert len(a) + 1 == len(b)
    lo, hi = bracket(a, b)
    al, ja_hi = evaluate(a, lo)
    ah, ja_lo = evaluate(a, hi)
    bl, jb_hi = evaluate(b, lo)
    bh, jb_lo = evaluate(b, hi)
    assert al * PRECISION < bl and ah * PRECISION > bh and PRECISION // 2 < lo
    p0, p1 = F(lo, PRECISION), F(hi, PRECISION)
    assert p0 < p1
    j0, j1 = jb_lo - ja_hi, jb_hi - ja_lo
    assert 0 < j0 < j1
    d0, d1 = j0 / (1 - p0) - 1, j1 / (1 - p1) - 1
    assert 0 < d0 < d1
    t0, t1 = t_bounds(p1)[0], t_bounds(p0)[1]
    s0, s1 = d0 / ((2 * n - 4) * t1 * t1), d1 / ((2 * n - 4) * t0 * t0)
    assert 0 < s0 < s1 and s1 - s0 < F(1, 10**7)
    cl, ch = n * p0**(2 * n - 4), n * p1**(2 * n - 4)
    print(n, display(p0, p1, 8), display(cl, ch, 6),
          display(d0, d1, 5), display(s0, s1, 5), flush=True)
    return p0, p1, cl, ch, d0, d1, s0, s1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    print("n  p2  c_n  K_A-K_B  normalized   (each number rounded down)")
    t = time.time()
    out = [test(n) for n in range(17, 20)]
    print(f"elapsed {time.time() - t:.1f}s")
    for x, y in zip(out, out[1:]):
        # right root p2, c_n, normalized slope strictly increasing;
        # K_A-K_B strictly decreasing, with disjoint rigorous intervals.
        assert x[1] < y[0]
        assert x[3] < y[2]
        assert x[4] > y[5]
        assert x[7] < y[6]
    print("n=17,18,19: right root, c_n and normalized slope increase; "
          "K_A-K_B decreases; all intervals disjoint.")