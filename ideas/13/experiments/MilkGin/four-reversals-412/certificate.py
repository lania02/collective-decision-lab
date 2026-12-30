"""Exact integer/interval certificate: under equal total shock strength, the
two-edge-deleted complete graphs already admit at least four strict reversals
at n = 412 (previously certified at n = 500 in raederhans PR #7, then n = 414).

Method (extends ideas/13/experiments/raederhans/adjacent-edge-shocks/
reversals/four.py):

  * p = 2^-5000: A wins.  Only the tree-union bound of FOUR.md section 2 is
    used; every inequality it needs is asserted below for n = 412.
  * p_A = 1/2 (p_B > 1/2): B wins.  Same section-2 tree proof; inequalities
    asserted below.
  * three rational p near 1: exact isolated-point polynomials S_A, S_B give
    the main difference.  Non-singleton cuts are bounded by U.  At the first
    near-1 point the crude cut bound is slightly too wide; we then replace the
    k=2 cut sum by exact inclusion-exclusion for each pair type (the only
    significant term), while k>=3 cuts keep the uniform beta bound.

No third-party libraries; requires Python 3.10+.  Run with assertions on:

    python -I -B certificate.py
"""
from decimal import Decimal, Context, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as Q
from math import comb
from collections import Counter
from functools import cache

N = 412
SCALE = 10**350


def isolated(d, ones, twos):
    """Polynomial (powers of p) for isolating a vertex of degree d.

    Of its neighbours, `ones` lack one edge and `twos` lack two edges.
    """
    out = Counter()
    ordinary = d - ones - twos
    for i in range(ones + 1):
        for j in range(twos + 1):
            for k in range(ordinary + 1):
                size = i + j + k
                power = size * (d + N - 3) - i - 2 * j - comb(size, 2)
                assert power >= 0
                out[power] += ((-1) ** size * comb(ordinary, k)
                               * comb(ones, i) * comb(twos, j))
    assert out[0] == 1 and sum(out.values()) == 0
    return out


def total(*classes):
    out = Counter()
    assert sum(c[0] for c in classes) == N
    for count, d, ones, twos in classes:
        for exponent, coeff in isolated(d, ones, twos).items():
            out[exponent] += count * coeff
    return out


A = total((N - 4, N - 1, 4, 0), (4, N - 2, 2, 0))
B = total((N - 3, N - 1, 2, 1), (2, N - 2, 1, 0), (1, N - 3, 0, 0))


def enclose(poly, p):
    """Exact rational interval containing poly(p), with termwise error bounds.

    M*p^k is computed by recursive integer lower floors; each rounded power
    has error < 2k units (four.py section 3).
    """
    assert 0 < p < 1

    @cache
    def low(k):
        if k == 0:
            return SCALE
        if k == 1:
            return p.numerator * SCALE // p.denominator
        h = k // 2
        return low(h) * low(k - h) // SCALE

    x = sum(c * low(k) for k, c in poly.items())
    error = sum(2 * k * abs(c) for k, c in poly.items())
    low.cache_clear()
    return Q(x - error, SCALE), Q(x + error, SCALE)


def beta_exact(p):
    z = p ** (2 * N - 4)
    return 1 - z + (N - 2) * (1 - p) * z * z / (2 * p * (1 - z))


def cuts(p, cap, kmin=2):
    """Common upper bound on empty-cut probabilities with smaller side >= kmin."""
    b = beta_exact(p)
    assert 0 < b < cap < 1
    poly = {k * (N - k) - 2: comb(N, k) for k in range(kmin, N // 2 + 1)}
    return enclose(poly, cap)[1]


# ---------------------------------------------------------------------------
# Exact pair-cut bound (k = 2 term) used at the first near-1 point.
# ---------------------------------------------------------------------------

PAIR_MISSING = {
    "A": [(0, 1), (2, 3)],
    "B": [(0, 1), (0, 2)],
}
PAIR_PREC = 100
CTX_LO = Context(prec=PAIR_PREC, rounding=ROUND_FLOOR)
CTX_HI = Context(prec=PAIR_PREC, rounding=ROUND_CEILING)
ZERO = Decimal(0)
ONE = Decimal(1)


class Iv:
    """Closed decimal interval with directed rounding at PAIR_PREC digits."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @staticmethod
    def integer(n):
        d = Decimal(n)
        return Iv(d, d)

    def __add__(self, other):
        if not isinstance(other, Iv):
            other = Iv.integer(other)
        return Iv(CTX_LO.add(self.lo, other.lo),
                  CTX_HI.add(self.hi, other.hi))

    def __mul__(self, other):
        if not isinstance(other, Iv):
            other = Iv.integer(other)
        lo = min(CTX_LO.multiply(self.lo, other.lo),
                 CTX_LO.multiply(self.lo, other.hi),
                 CTX_LO.multiply(self.hi, other.lo),
                 CTX_LO.multiply(self.hi, other.hi))
        hi = max(CTX_HI.multiply(self.lo, other.lo),
                 CTX_HI.multiply(self.lo, other.hi),
                 CTX_HI.multiply(self.hi, other.lo),
                 CTX_HI.multiply(self.hi, other.hi))
        return Iv(lo, hi)

    __rmul__ = __mul__
    __radd__ = __add__

    def __truediv__(self, other):
        if not isinstance(other, Iv):
            other = Iv.integer(other)
        assert other.lo > 0 or other.hi < 0
        quotients_lo = [CTX_LO.divide(self.lo, other.lo),
                        CTX_LO.divide(self.lo, other.hi),
                        CTX_LO.divide(self.hi, other.lo),
                        CTX_LO.divide(self.hi, other.hi)]
        quotients_hi = [CTX_HI.divide(self.lo, other.lo),
                        CTX_HI.divide(self.lo, other.hi),
                        CTX_HI.divide(self.hi, other.lo),
                        CTX_HI.divide(self.hi, other.hi)]
        return Iv(min(quotients_lo), max(quotients_hi))


def iv_pow(base, exponent):
    assert exponent >= 0
    out = Iv(ONE, ONE)
    cur = base
    while exponent:
        if exponent & 1:
            out = out * cur
        exponent >>= 1
        if exponent:
            cur = cur * cur
    return out


def fraction_iv(p):
    # The three p values used at near 1 have terminating 7-digit decimals.
    d = Decimal(p.numerator) / Decimal(p.denominator)
    assert Q(d) == p
    return Iv(d, d)


def pair_signatures(missing):
    """Count vertex-pair types up to equality of all local data."""
    missing = {tuple(sorted(e)) for e in missing}

    def adj(x, y):
        return x != y and tuple(sorted((x, y))) not in missing

    deg = [sum(1 for y in range(N) if adj(x, y)) for x in range(N)]
    # Only endpoints of the two missing edges can fail to be ordinary
    # (degree N-1, adjacent to both members of the pair).  This keeps the
    # pair classification O(N^2) instead of recomputing all N outsiders.
    special_all = sorted({w for e in missing for w in e})
    cnt = Counter()
    for u in range(N):
        for v in range(u + 1, N):
            cats = Counter()
            for x in special_all:
                if x != u and x != v:
                    cats[(deg[x], adj(u, x), adj(v, x))] += 1
            ordinary = N - 2 - sum(cats.values())
            if ordinary:
                cats[(N - 1, True, True)] += ordinary
            sig = (deg[u], deg[v], adj(u, v), tuple(sorted(cats.items())))
            cnt[sig] += 1
    return cnt


def pair_cut_interval(sig, p):
    """Rigorous interval enclosure of a fixed pair-cut's empty probability.

    For outside vertices x, inclusion-exclusion over star-edge subsets
    A (at u) and B (at v) gives the ordinary-vertex factor
      1 - p^(du-2+deg x) X - p^(dv-2+deg x) Y
        + p^(du-2+deg x + dv-2+deg x - 1) XY.
    Ordinary vertices (degree N-1 adjacent to both u and v) are raised to the
    k-th power with a two-variable recurrence; the at most four exceptional
    vertices multiply as a small polynomial.  Finally X^i Y^j gets the shared
    pair correction p^(-C(i,2)-C(j,2)).  Every decimal operation is directed
    outward, so [lo, hi] encloses the exact rational value.
    """
    du, dv, _, cats = sig
    k = 0
    defects = []
    for (deg, au, av), count in cats:
        if deg == N - 1 and au and av:
            k += count
        else:
            defects += [(deg, au, av)] * count

    D = {(0, 0): Iv(ONE, ONE)}
    for deg, au, av in defects:
        opts = {(0, 0): Iv(ONE, ONE)}
        if au:
            opts[(1, 0)] = iv_pow(p, du - 2 + deg) * -1
        if av:
            opts[(0, 1)] = iv_pow(p, dv - 2 + deg) * -1
        if au and av:
            opts[(1, 1)] = iv_pow(p, (du - 2 + deg) + (dv - 2 + deg) - 1)
        ND = {}
        for (i0, j0), c0 in D.items():
            for (di, dj), c1 in opts.items():
                key = (i0 + di, j0 + dj)
                ND[key] = ND.get(key, Iv(ZERO, ZERO)) + c0 * c1
        D = ND

    a = iv_pow(p, (du - 2) + (N - 1))
    b = iv_pow(p, (dv - 2) + (N - 1))
    d = iv_pow(p, (du - 2) + (N - 1) + (dv - 2) + (N - 1) - 1)

    # G[i][j] = [X^i Y^j] (1 - aX - bY + dXY)^k
    G = [[Iv(ZERO, ZERO) for _ in range(k + 1)] for _ in range(k + 1)]
    row0 = G[0]
    neg_b = b * -1
    for j in range(k + 1):
        row0[j] = iv_pow(neg_b, j) * comb(k, j)
    for i in range(1, k + 1):
        row = G[i]
        prev = G[i - 1]
        for j in range(k + 1):
            val = prev[j] * (a * (i - 1 - k))
            if j:
                val = val + row[j - 1] * (b * i)
                val = val + prev[j - 1] * (d * (k - i + 1))
            row[j] = val / i

    q = Iv(ONE, ONE) / p
    maxi = k + max(di for di, _ in D)
    maxj = k + max(dj for _, dj in D)
    QI = [Iv(ONE, ONE)] * (maxi + 1)
    QJ = [Iv(ONE, ONE)] * (maxj + 1)
    step = Iv(ONE, ONE)
    for i in range(1, maxi + 1):
        QI[i] = QI[i - 1] * step
        step = step * q
    step = Iv(ONE, ONE)
    for j in range(1, maxj + 1):
        QJ[j] = QJ[j - 1] * step
        step = step * q

    total = Iv(ZERO, ZERO)
    for (di, dj), cD in D.items():
        s = Iv(ZERO, ZERO)
        for I in range(k + 1):
            row = G[I]
            rs = Iv(ZERO, ZERO)
            for J in range(k + 1):
                rs = rs + row[J] * QJ[J + dj]
            s = s + rs * QI[I + di]
        total = total + cD * s
    return total


def pair_cut_upper(graph, p):
    """Rigorous interval upper bound on the sum of k=2 empty-cut probabilities."""
    pd = fraction_iv(p)
    V = Iv(ZERO, ZERO)
    for sig, count in pair_signatures(PAIR_MISSING[graph]).items():
        V = V + pair_cut_interval(sig, pd) * count
    assert V.lo > 0 and V.hi - V.lo < Decimal('1e-50')
    return Q(V.hi)


def point(p, winner):
    """Certify the sign of Delta(p) = R_A(p) - R_B(p^(1-1/v)) near 1."""
    assert 0 < p < 1 and winner in (+1, -1)
    u = N * comb(N - 1, 2) - 4 * (N - 2)
    v = u + 1
    # p_B = p^(1-1/v) is bracketed by lo and hi (FOUR.md section 3).
    lo = p * (1 + (1 - p) / v)
    hi = p + (1 - p) / v
    assert p < lo < hi < 1
    b = beta_exact(p)
    cap = Q(int(b * 10**9) + 2, 10**9)
    assert b < cap < 1
    sa0, sa1 = enclose(A, p)
    sb0 = enclose(B, hi)[0]
    sb1 = enclose(B, lo)[1]
    err = 2 * cuts(p, cap)
    lower = sb0 - sa1 - err
    upper = sb1 - sa0 + err
    used_pair = False
    if (winner > 0 and lower <= 0) or (winner < 0 and upper >= 0):
        used_pair = True
        err = (pair_cut_upper("A", p) + pair_cut_upper("B", p)
               + cuts(p, cap, kmin=3))
        lower = sb0 - sa1 - err
        upper = sb1 - sa0 + err
    if winner > 0:
        assert lower > 0
    else:
        assert upper < 0

    def sci(q):
        x = float(q)
        return f"{x:.3e}"

    print(f"p = {p} = {float(p):.7f}")
    print(f"    winner {'A' if winner > 0 else 'B'};  "
          f"Delta in [{sci(lower)}, {sci(upper)}];  "
          f"cut error {'2U_pair+U3' if used_pair else '2U'} <= {sci(err)}")



def trees():
    """Assert every inequality used by the two tree-union bounds at N=412."""
    n, L = N, N - 2
    e0 = 3 * comb(n - 1, 2) - 4
    v = n * comb(n - 1, 2) - 4 * (n - 2) + 1
    assert n**L < 2 ** (5000 * (v - e0) // v)   # p = 2^-5000: A wins
    assert n**3 < 2 ** (L - 2)
    assert n**2 * 2**3 <= 2 ** (L // 2)
    assert 2 * n**5 * 2**4 <= 2**L
    assert n**6 <= 2**L and L >= 12
    assert 2 * n**2 <= 2 ** (2 * n - 8)
    assert (n - 3) * (n - 4) > 20 * n
    print("p = 2^-5000: A (tree union bound; all asserts hold)")
    print("p = 1/2:     B (tree bounds; all asserts hold)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    u = N * comb(N - 1, 2) - 4 * (N - 2)
    print(f"n={N}, shock counts {u} and {u + 1}")
    trees()
    # Increasing p order (p = 2^-5000 < 1/2 < p1 < p2 < p3 < 1).
    point(Q(4982631, 5000000), +1)
    point(Q(4987937, 5000000), -1)
    point(Q(4991553, 5000000), +1)
    assert Q(1, 2) < Q(4982631, 5000000) < Q(4987937, 5000000) < Q(4991553, 5000000) < 1
    print("Equal total rate: winners at increasing p are A, B, A, B, A "
          "-> at least four strict reversals.")
