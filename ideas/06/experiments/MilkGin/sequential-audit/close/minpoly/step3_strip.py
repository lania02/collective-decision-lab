# -*- coding: utf-8 -*-
"""Strip explicit extraneous leading-coefficient factors from R(q); inspect residual."""
import json, os
from fractions import Fraction as F
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(HERE, "R_q.json")))["coeffs_low_to_high"]


def div_intpoly(a, b):
    """exact division of integer polys; returns quotient or None."""
    a = a[:]
    while len(a) > 1 and a[-1] == 0:
        a.pop()
    b = b[:]
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    if b == [0]:
        return None
    q = [0] * max(1, len(a) - len(b) + 1)
    rem = a[:]
    while len(rem) - 1 >= len(b) - 1 and rem != [0]:
        dr = len(rem) - 1
        db = len(b) - 1
        if rem[-1] % b[-1] != 0:
            return None
        c = rem[-1] // b[-1]
        q[dr - db] = c
        for j in range(db + 1):
            rem[dr - db + j] -= c * b[j]
        rem = [x for x in rem]
        while len(rem) > 1 and rem[-1] == 0:
            rem.pop()
    if any(x != 0 for x in rem):
        return None
    return q


def val(poly, q):
    s = F(0)
    for c in reversed(poly):
        s = s * q + c
    return s


factors = {
    "g=(1-q)^2(1-2q)": [1, -4, 5, -2],
    "(1-q)": [1, -1],
    "(1-2q)": [1, -2],
    "(3q-2)": [-2, 3],
    "(q-1)": [-1, 1],
    "(2q-3)": [-3, 2],
}

cur = R[:]
for name, f in factors.items():
    cnt = 0
    while True:
        qq = div_intpoly(cur, f)
        if qq is None:
            break
        cur = qq
        cnt += 1
    print(f"{name}: exponent {cnt}, residual degree {len(cur)-1}")

print("residual coeffs:", cur)
json.dump({"coeffs_low_to_high": cur}, open(os.path.join(HERE, "R_residual.json"), "w"))
