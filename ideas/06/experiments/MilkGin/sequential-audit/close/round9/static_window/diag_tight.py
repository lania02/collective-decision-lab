# -*- coding: utf-8 -*-
"""R9 紧包络诊断：sympy 闭式多项式、全局网格定位极值、梯度/Hessian、最劣盒包络分解。"""
import os, sys
from fractions import Fraction as F
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9

r1, r2, r3 = sp.symbols("r1 r2 r3", nonnegative=True)
RS = [r1, r2, r3]


def poly_to_expr(poly):
    e = 0
    for (a, b, c), v in poly.items():
        e += sp.Rational(v.numerator, v.denominator) * r1**a * r2**b * r3**c
    return sp.simplify(e)


def expr_to_np(e, P):
    f = sp.lambdify(RS, e, "numpy")
    return f(P[:, 0], P[:, 1], P[:, 2])


def main():
    wd, wp = F(7, 24), F(1, 24)   # 1.672 新有理候选
    polys = R9.polys_f(wd, wp)
    for ch, poly in polys.items():
        e = poly_to_expr(poly)
        print(f"\n[{ch}] f = {e}")
        g = [sp.diff(e, r) for r in RS]
        H = sp.hessian(e, RS)
        print(f"  gradient: {[sp.simplify(x) for x in g]}")
        print(f"  Hessian:\n{sp.simplify(H)}")

    # 全局网格扫描（D 内），找各 chamber 最大
    h = float(F(418, 625))
    g = np.linspace(0, 1, 121)
    Gx, Gy, Gz = np.meshgrid(g, g, g, indexing="ij")
    P = np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], -1)
    dm = np.maximum.reduce([P[:, 0]+P[:, 1]+P[:, 2], 1-P[:, 0]+P[:, 1]+P[:, 2],
                            1-P[:, 1]+P[:, 0]+P[:, 2], 1-P[:, 2]+P[:, 0]+P[:, 1]])
    P = P[dm <= 1 + h + 1e-12]
    print(f"\nD 内点数 n={len(P)}")
    for ch, poly in polys.items():
        e = poly_to_expr(poly)
        v = expr_to_np(e, P)
        k = int(v.argmax())
        print(f"  [{ch}] grid_max={v[k]:.7f} @ {np.round(P[k],4).tolist()}")

    # 最优点附近梯度/Hessian 数值
    e = poly_to_expr(polys["J2"])
    v = expr_to_np(e, P)
    k = int(v.argmax()); pt = P[k]
    print(f"\nJ2 最优点 {np.round(pt,5).tolist()} f={v[k]:.7f}")
    gnum = [float(sp.lambdify(RS, gg, "numpy")(pt[0], pt[1], pt[2])) for gg in
            [sp.diff(e, r) for r in RS]]
    Hnum = np.array([[float(sp.lambdify(RS, H[i, j], "numpy")(pt[0], pt[1], pt[2]))
                      for j in range(3)] for i in range(3)])
    print(f"  梯度={np.round(gnum,5).tolist()}")
    print(f"  Hessian ev={np.round(np.linalg.eigvalsh(Hnum),5).tolist()}")


if __name__ == "__main__":
    main()
