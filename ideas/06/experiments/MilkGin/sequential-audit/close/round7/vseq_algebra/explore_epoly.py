# -*- coding: utf-8 -*-
"""R7 探索 1：sympy 转录 3 参顺序族 E_a(r; m,n,w)，核对驻点数值与次数结构。

口径（exact_static / poly3）：c=1/5；R_b = acc_amax - acc_b；
策略 leaf A (x1=1,x2=0): m MAJ + (1-m)/2 (J_j+J_l)；
leaf B (x1=0,c2,x2=0): n MAJ + w J_third + v J_c2, v=1-n-w；
(x1=1,x2=1)->J_i；(x1=0,x2=1)->J_c2；根 1/3；x1=0 另两类各 1/2。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from exact_static import ACC  # noqa: acc_lin dicts

x, y, z, m, n, w = sp.symbols("x y z m n w")
XV = [x, y, z]
C = sp.Rational(1, 5)


def acc_expr(a):
    """acc_a as sympy expression in x,y,z (mirrors exact_static.acc_lin)."""
    if a == 0:
        return 1 - C*(x+y+z)
    idx = [i for i in range(3) if i != a-1]
    out = 1 - C + C*XV[a-1]
    for jj in idx:
        out = out - C*XV[jj]
    return sp.expand(out)


ACCX = [acc_expr(a) for a in range(4)]


def Rvec(a):
    return [sp.expand(ACCX[a] - ACCX[b]) for b in range(4)]


def E_poly3(a, mSym=m, nSym=n, wSym=w):
    """复刻 poly3.E_poly3，sympy 符号系数。v=1-n-w。"""
    v = 1 - nSym - wSym
    R = Rvec(a)
    total = sp.Integer(0)
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        xi, one_i = XV[i], 1 - XV[i]
        # branch x1=1, c2=i
        b1 = xi*(xi*R[i+1] + one_i*(
            mSym*R[0] + (1-mSym)/2*R[j+1] + (1-mSym)/2*R[l+1]))
        # branch x1=0, c2=j / c2=l
        b_j = XV[j]*R[j+1] + (1-XV[j])*(nSym*R[0] + wSym*R[l+1] + v*R[j+1])
        b_l = XV[l]*R[l+1] + (1-XV[l])*(nSym*R[0] + wSym*R[j+1] + v*R[l+1])
        b0 = (1-xi)*(b_j + b_l)/2
        total = sp.expand(total + b1 + b0)
    return sp.expand(total/3)


Es = [E_poly3(a) for a in range(4)]


if __name__ == "__main__":
    print("=== E_a 次数结构 ===")
    for a, E in enumerate(Es):
        P = sp.Poly(E, x, y, z, m, n, w)
        print(f"chamber {a}: r-deg={[P.degree(XV[i]) for i in range(3)]}, "
              f"deg m={P.degree(m)}, n={P.degree(n)}, w={P.degree(w)}")

    MA, NB, WB = F(36883, 10**6), F(11963, 20000), F(8037, 20000)
    p0 = [F(64161, 10**6)] * 3
    p1 = [F(2928841, 10**7), F(2928841, 10**7), F(8693537, 10**7)]
    for tag, r in (("p0", p0), ("p1", p1)):
        print(f"\n=== {tag} r={[float(v) for v in r]} ===")
        vals = []
        for a, E in enumerate(Es):
            v = sp.simplify(E.subs({x: r[0], y: r[1], z: r[2], m: MA, n: NB, w: WB}))
            vals.append(v)
            print(f"  E_{a} = {v} = {float(v):.10f}")
        print("  max chamber:", max(range(4), key=lambda a: vals[a]))
