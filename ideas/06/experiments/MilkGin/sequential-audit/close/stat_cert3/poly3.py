# -*- coding: utf-8 -*-
"""3 参顺序族多项式（Fraction 精确），复刻 seq_poly.E_poly 的结构。

策略（first audit i，others j,l），根 1/3 均匀：
  x1=1 -> c2=i:
    x2=1 -> J_i
    x2=0 -> mA MAJ + (1-mA)/2 J_j + (1-mA)/2 J_l
  x1=0 -> c2 in {j,l} 1/2:
    c2=j, x2=1 -> J_j ; x2=0 -> nB MAJ + w J_l + v J_j,  v=1-nB-w
    c2=l, x2=1 -> J_l ; x2=0 -> nB MAJ + w J_j + v J_l
"""
import sys, os
from fractions import Fraction as F
_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(os.path.dirname(_HERE))
sys.path.insert(0, _ROOT)
from exact_static import lin, padd, pscale, pmul, ACC, peval

XVAR = [lin([0,1,0,0]), lin([0,0,1,0]), lin([0,0,0,1])]
ONE = lin([1,0,0,0])


def one_m(i):
    return padd(ONE, pscale(XVAR[i], -1))


def E_poly3(argmax, mA, nB, w):
    """E(r) 多项式字典，chamber argmax（0 MAJ, 1..3 J）。"""
    mA, nB, w = F(mA), F(nB), F(w)
    v = F(1) - nB - w
    R = [padd(ACC[argmax], pscale(ACC[b], -1)) for b in range(4)]
    total = {}
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        xi, one_i = XVAR[i], one_m(i)
        # branch x1=1, c2=i
        b1 = pmul(xi, padd(
            pmul(xi, R[i+1]),
            pmul(one_i, padd(
                padd(pscale(R[0], mA), pscale(R[j+1], (1-mA)/2)),
                pscale(R[l+1], (1-mA)/2)))))
        # branch x1=0, c2=j
        b_j = padd(pmul(XVAR[j], R[j+1]),
                   pmul(one_m(j), padd(pscale(R[0], nB),
                                       padd(pscale(R[l+1], w), pscale(R[j+1], v)))))
        b_l = padd(pmul(XVAR[l], R[l+1]),
                   pmul(one_m(l), padd(pscale(R[0], nB),
                                       padd(pscale(R[j+1], w), pscale(R[l+1], v)))))
        b0 = pmul(one_i, pscale(padd(b_j, b_l), F(1, 2)))
        total = padd(total, padd(b1, b0))
    return pscale(total, F(1, 3))
