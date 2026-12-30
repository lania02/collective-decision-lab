"""Exact root counts at n = 17, 18 under equal total shock strength.

Inputs are the integer coefficient tables of PR #7 (raederhans, head 3a9f31a):
  m17.json  (uniform/m17.json)   n = 17, u = 1980, v = 1981
  f18.json  (pivot/f18.json)     n = 18, u = 2384, v = 2385
Both files are copied verbatim here and checked by SHA-256 below.

The verification is a self-contained copy of the method in PR #7's
reversals/roots.py: Mobius/binomial transform sign variations with
Descartes' rule, then exact rational sign checks bracketing the roots.

Run with assertions on (about 8 minutes on a 2-core machine):

    python -I -B roots_17_18.py
"""
import hashlib
import json
import sys
import time
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILES = {
    17: ("m17.json", "42d5f4267956725de75bdac9a99e5f999149ae182796a9bacdd9b8b64f334d25"),
    18: ("f18.json", "1d9f2d2ed1baea71556b26ae43a5941497d057e8368989b55e190f5c60925039"),
}


def value(row, x):
    a = 0
    for w in reversed(row):
        a = a * x + w
    return a


def powers(row):
    """Coefficients after p=1/(1+x) and clearing the denominator."""
    d = len(row) - 1
    ans = [0] * (d + 1)
    for i, c in enumerate(row):
        if c:
            for j in range(d - i + 1):
                ans[j] += c
                c = c * (d - i - j) // (j + 1)
    return ans


def variations(a, b, total):
    """Indices of sign changes of [x^j](1+x)^D F(1/(1+x)) for F = R_A - R_B.

    For total=True, F(t) = R_A(t^v) - R_B(t^u), D = u*v.
    """
    u, v = len(a) - 1, len(b) - 1
    degree = u * v if total else v
    terms = {}
    for row, jump, sign in ((a, v if total else 1, 1), (b, u if total else 1, -1)):
        for i, c in enumerate(row):
            h = degree - jump * i
            terms[h] = terms.get(h, 0) + sign * c
    terms = [(h, c) for h, c in sorted(terms.items(), reverse=True) if c]
    assert terms[0][1] > 0
    last = 0
    indices = []
    for j in range(terms[0][0] + 1):
        val = sum(w for h, w in terms)
        if val:
            sign = 1 if val > 0 else -1
            if sign != last:
                indices.append((j, sign))
                last = sign
        if j % 10 == 0 and terms[0][1] > sum(abs(w) for h, w in terms[1:]):
            # For h<H, C(h,j)/C(H,j) can only decrease as j increases.
            break
        terms = [(h, w * (h - j) // (j + 1)) for h, w in terms if h > j]
    assert [s for _, s in indices] == [1, -1, 1]  # at most two positive roots
    return [j for j, _ in indices], j


def exact_sign(a, b, p, total, sign):
    """Use an adverse dyadic bound for B's parameter in the total-rate model."""
    q = p
    if total:
        u, v = len(a) - 1, len(b) - 1
        scale = 1 << 64
        lo, hi = 0, scale
        num, den = p.numerator**u * scale**v, p.denominator**u
        while lo + 1 < hi:
            k = (lo + hi) // 2
            if k**v * den <= num:
                lo = k
            else:
                hi = k
        q = Q(hi if sign > 0 else lo, scale)
    assert sign * (value(a, p) - value(b, q)) > 0


def brackets(a, b, total):
    """Decimal arithmetic only proposes brackets; exact_sign certifies them."""
    grid = 10**8
    result = []
    with localcontext() as ctx:
        ctx.prec = 160
        exponent = Decimal(len(a) - 1) / (len(b) - 1)
        for lo, hi, sign in [(0, grid // 2, 1), (grid // 2, grid, -1)]:
            while lo + 1 < hi:
                k = (lo + hi) // 2
                p = Decimal(k) / grid
                q = p**exponent if total else p
                if sign * (value(a, p) - value(b, q)) > 0:
                    lo = k
                else:
                    hi = k
            exact_sign(a, b, Q(lo, grid), total, sign)
            exact_sign(a, b, Q(hi, grid), total, -sign)
            result.append((lo, hi))
    return result


def verify(n, path):
    a, b = json.loads(path.read_text())
    u = n * comb(n - 1, 2) - 4 * (n - 2)
    e = 3 * comb(n - 1, 2) - 5
    for i, row in enumerate((a, b)):
        assert len(row) == u + i + 1
        assert all(type(w) is int for w in row) and sum(row) == 1
        assert not any(row[:e + i]) and row[e + i] == (6 * (n - 3) if i else 8)
        count = powers(row)
        assert all(0 <= y <= comb(u + i, j) for j, y in enumerate(count))
    for total in (False, True):
        changes, end = variations(a, b, total)
        interval = brackets(a, b, total)
        name = "total rate" if total else "pairwise"
        print(f"n={n} {name}: sign changes at j={changes}, checked through {end}, "
              f"roots in ({interval[0][0]}/1e8,{interval[0][1]}/1e8) and "
              f"({interval[1][0]}/1e8,{interval[1][1]}/1e8)", flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    for n, (name, digest) in FILES.items():
        p = HERE / name
        assert hashlib.sha256(p.read_bytes()).hexdigest() == digest
        t = time.time()
        verify(n, p)
        print(f"  done n={n} in {time.time() - t:.1f}s", flush=True)
    print("n=17,18: both models have exactly two simple roots.")