"""Certify the normalized-gap coefficient sign structure for n = 17, 18, 19.

This is the same exact-integer convolution as PR #7 uniform/slope.py, which
checks 9 <= n <= 17, extended by two scales with the new f18/f19 tables.
Only two sign changes, (+, -), occur; hence W has exactly one positive zero
and F_n has a unique interior maximum on the whole interval (same sign
argument as uniform/SLOPE.md).

Run with assertions on:

    python -I -B unimodal_17_19.py
"""
from fractions import Fraction as Q
from pathlib import Path
from math import prod
import hashlib
import json
import time

HERE = Path(__file__).resolve().parent
FILES = {
    17: ("m17.json", "42d5f4267956725de75bdac9a99e5f999149ae182796a9bacdd9b8b64f334d25"),
    18: ("f18.json", "1d9f2d2ed1baea71556b26ae43a5941497d057e8368989b55e190f5c60925039"),
    19: ("pivot19/f19.json", "c12dec87f7d039bb0b32cdac75fc46619079f3ae69f7a752d5999d158e3aa843"),
}
EXPECTED_CHANGES = {17: [(16, 1), (1140, -1)],
                    18: [(17, 1), (1330, -1)],
                    19: [(18, 1), (1536, -1)]}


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


def value(row, x):
    a = 0
    for w in reversed(row):
        a = a * x + w
    return a


def derivative(a):
    return [i * x for i, x in enumerate(a) if i]


def check(n):
    name, digest = FILES[n]
    path = HERE / name
    assert hashlib.sha256(path.read_bytes()).hexdigest() == digest
    A, B = json.loads(path.read_text())
    a, b = powers(A), powers(B)
    u = len(a) - 1
    k = [(u - j) * a[j] - (j + 1) * a[j + 1] for j in range(u)]
    assert min(k) >= 0 and max(k) > 0
    d = [x - y - z for x, y, z in zip(b, a + [0], [0] + a, strict=True)]
    m = [x + y for x, y in zip(d + [0], [0] + d, strict=True)]
    den = [0, 0] + k
    # x(M' N - M N'), where x=(1-p)/p. No division of coefficients.
    terms = [(i, c) for i, c in enumerate(m) if c]
    w = [0] * (len(den) + len(m) - 1)
    for j, y in enumerate(den):
        if y:
            for i, c in terms:
                w[i + j] += (i - j) * y * c
    changes = []
    for i, c in enumerate(w):
        if c:
            sign = 1 if c > 0 else -1
            if not changes or changes[-1][1] != sign:
                changes.append((i, sign))
    assert changes == EXPECTED_CHANGES[n], changes
    if n == 17:
        # Cross-check the extension against checks already in slope.py.
        assert -d[7] == prod(range(1, 14, 2))
        assert value(w, Q(2, 5)) > 0
        assert (5**n) * n**2 < 7**n
        for p, sgn in ((Q(4, 5), -1), (Q(9, 10), 1)):
            assert sgn * (value(A, p) * value(derivative(B), p) -
                          value(B, p) * value(derivative(A), p)) > 0
    print(n, changes, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    print("n  sign changes of W coefficients")
    t = time.time()
    for n in range(17, 20):
        check(n)
    print(f"elapsed {time.time() - t:.1f}s")
    print("For n=17,18,19 the coefficients of W change sign exactly twice, "
          "first at degree n-1, then once to negative.")