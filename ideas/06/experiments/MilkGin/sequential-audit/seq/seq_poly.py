# -*- coding: utf-8 -*-
"""Sequential symmetric policy: E(r) as polynomial dict, per argmax chamber.

Policy (first audit i, others j,l), root 1/3:
  x1=1 -> c2=i:
    x2=1 -> J_i
    x2=0 -> m MAJ + (1-m)/2 J_j + (1-m)/2 J_l
  x1=0 -> c2 in {j,l} 1/2:
    c2=j, x2=1 -> J_j ; x2=0 -> n MAJ + (1-n) J_l
    c2=l, x2=1 -> J_l ; x2=0 -> n MAJ + (1-n) J_j
"""
import sys, os
from fractions import Fraction as F
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE)
sys.path.insert(0, os.path.dirname(_HERE))
from exact_static import lin, padd, pscale, pmul, ACC, peval

XVAR = [lin([0,1,0,0]), lin([0,0,1,0]), lin([0,0,0,1])]
ONE = lin([1,0,0,0])


def _xi(i):
    return XVAR[i]


def one_m(i):
    return padd(ONE, pscale(XVAR[i], -1))


def E_poly(argmax, m, n):
    """E(r) polynomial for chamber where argmax action = argmax (0 MAJ, 1..3 J)."""
    R = [padd(ACC[argmax], pscale(ACC[b], -1)) for b in range(4)]
    m = F(m); n = F(n)
    total = {}
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        xi, one_i = XVAR[i], one_m(i)
        # branch x1=1, c2=i
        b1 = pmul(xi, padd(
            pmul(xi, R[i+1]),
            pmul(one_i, padd(
                padd(pscale(R[0], m), pscale(R[j+1], (1-m)/2)),
                pscale(R[l+1], (1-m)/2)))))
        # branch x1=0, c2 in {j,l} 1/2
        b_j = padd(pmul(XVAR[j], R[j+1]),
                   pmul(one_m(j), padd(pscale(R[0], n), pscale(R[l+1], 1-n))))
        b_l = padd(pmul(XVAR[l], R[l+1]),
                   pmul(one_m(l), padd(pscale(R[0], n), pscale(R[j+1], 1-n))))
        b0 = pmul(one_i, pscale(padd(b_j, b_l), F(1, 2)))
        total = padd(total, padd(b1, b0))
    return pscale(total, F(1, 3))
