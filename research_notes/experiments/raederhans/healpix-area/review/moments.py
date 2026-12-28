"""Sanity checks for the asymptotic laws. No certification by floating point."""
from math import fsum, log, pi, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from area import sweep


def contributions(n):
    rows = list(sweep(n))
    pole, cap, seam, belt = [
        fsum(m*abs(e) for r, j, m, e in rows if condition(r))
        for condition in (lambda r: r == 1, lambda r: 1 < r < n,
                          lambda r: r == n, lambda r: r > n)]
    raw = pole+cap+seam+belt
    rms = sqrt(fsum(m*e*e for r, j, m, e in rows)/12)
    return raw-pi*pi/(9*sqrt(3))*log(n), rms, seam, belt


if __name__ == "__main__":
    print(" N        residual       N * RMS    transition    equatorial")
    for k in range(4, 11):
        print(f"{2**k:4d}", *(f"{x:13.8f}" for x in contributions(2**k)))
