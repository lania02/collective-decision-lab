"""Critical total-rate sharing parameter lambda*(s).

Uses the fixed-edge-survival window of PR #7 WINDOW.md.  For s in (0, 1],
z_s is the unique solution in (0, 1/4) of

    s = z (1+z)^(2/z),

a_s = log(1+z_s)/z_s, and lambda*(s) is the value of lambda at which the
order-1/n coefficient K_lambda(a_s) vanishes:

    K_lambda(a) = K_0(a) - 2 lambda a (2z + z^2/2),
    K_0(a) = 4 a z - 2 a^2 z(1+z)
             + z^2 (1 - a(1+z))^2 / (1/a + z(1+z)).

Run with assertions on:

    python -I -B threshold.py
"""
from decimal import Decimal, localcontext


def constants(s):
    """Return z_s, a_s, K_0(a_s), lambda*(s) at high precision."""
    with localcontext() as ctx:
        ctx.prec = 100
        s = Decimal(s)
        lo, hi = Decimal(0), Decimal("0.25")
        for _ in range(400):
            mid = (lo + hi) / 2
            if mid * (1 + mid) ** (Decimal(2) / mid) > s:
                hi = mid
            else:
                lo = mid
        z = (lo + hi) / 2
        # Bisection stops at 400 bits; verify the defining equation tightly.
        residual = z * (1 + z) ** (Decimal(2) / z) - s
        assert abs(residual) < Decimal("1e-80"), residual
        a = ((1 + z).ln()) / z
        k0 = 4 * a * z - 2 * a * a * z * (1 + z) \
             + z * z * (1 - a * (1 + z)) ** 2 / (1 / a + z * (1 + z))
        denom = 2 * a * (2 * z + z * z / 2)
        lam = k0 / denom
        # WINDOW.md proves K_0(a_s)>0 at ell=1.
        assert k0 > 0 and denom > 0 and lam > 0
        return z, a, k0, lam


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    print("s        z_s          a_s          K_0(a_s)     lambda*(s)")
    for s in ("0.25", "0.5", "0.75", "1"):
        z, a, k0, lam = constants(s)
        print(f"{s:>4}  {z:.12f}  {a:.12f}  {k0:.12f}  {lam:.15f}")
    z, a, k0, lam = constants("1")
    print("\ns=1 high precision:")
    print("z_1      =", f"{z:.30f}")
    print("a_1      =", f"{a:.30f}")
    print("K_0(a_1) =", f"{k0:.30f}")
    print("lambda*  =", f"{lam:.30f}")