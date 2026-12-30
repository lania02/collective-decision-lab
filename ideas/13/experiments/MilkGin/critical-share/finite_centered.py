"""Centered finite-size diagnostic for the critical sharing parameter.

For n <= 19, evaluate Delta_lambda(e^{-a_1/n}) at the limiting window
center a_1 = 0.929314619494... (s=1) and report the lambda at which the
value changes sign.  The limiting value is lambda* = 0.445722258244...

Rows n=17,18,19 use the copies carried in this folder; rows 9-14
and 15-16 are read from a PR #7 adjacent-edge-shocks checkout if a path is
passed as the first argument:

    python -I -B finite_centered.py [path/to/adjacent-edge-shocks]

The output is a finite-n diagnostic, not a proof of the asymptotic limit.
"""
from decimal import Decimal, localcontext, getcontext
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
A1 = Decimal("0.92931461949452015634066825857596735484")


def rows(n, pr7):
    if n in (17, 18, 19):
        if n == 17:
            return json.loads((HERE / "m17.json").read_text())
        if n == 18:
            return json.loads((HERE / "f18.json").read_text())
        return json.loads((HERE / "f19.json").read_text())
    if pr7 is None:
        return None
    p = Path(pr7)
    if n <= 14:
        data = json.loads((p / "finite" / f"n{n}.json").read_text())
        return data["matching"], data["adjacent"]
    return json.loads((p / "reversals" / f"b{n}.json").read_text())


def value(row, x):
    a = Decimal(0)
    for w in reversed(row):
        a = a * x + w
    return a


def centered_lambda(n, A, B):
    v = len(B) - 1

    def delta(lam):
        lam = Decimal(lam)
        p_a = (-A1 / Decimal(n)).exp()
        p_b = (-(Decimal(1) - lam / Decimal(v)) * A1 / Decimal(n)).exp()
        return value(A, p_a) - value(B, p_b)

    d0, d1 = delta(0), delta(1)
    assert d0 > 0 > d1, (n, d0, d1)
    lo, hi = Decimal(0), Decimal(1)
    for _ in range(80):
        mid = (lo + hi) / 2
        if delta(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    getcontext().prec = 180
    pr7 = sys.argv[1] if len(sys.argv) > 1 else None
    print("n   lambda_c(a_1)   Delta(0) sign   Delta(1) sign")
    vals = []
    for n in range(9, 20):
        pair = rows(n, pr7)
        if pair is None:
            continue
        A, B = pair
        lam = centered_lambda(n, A, B)
        vals.append((n, lam))
        print(f"{n:>2}  {lam:.10f}       A               B")
    if len(vals) >= 2:
        n1, l1 = vals[-2]
        n2, l2 = vals[-1]
        c = (l1 - l2) / (Decimal(1) / n1 - Decimal(1) / n2)
        extrap = l2 - c / n2
        print(f"\nTwo-point 1/n extrapolation from n={n1},{n2}: "
              f"{extrap:.6f} (limit 0.445722...)")
    print("All centered signs change between lambda=0 and lambda=1.")