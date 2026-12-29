# -*- coding: utf-8 -*-
"""R9 探查：多项式结构、Hessian、数值 sup、包络松紧诊断（只读，不进证书链）。"""
import os, sys, json
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9


def iv_eval(poly, box):
    lo = hi = F(0)
    for (a, b, c), coef in poly.items():
        t = (coef, coef)
        for iv, e in zip(box, (a, b, c)):
            if e:
                l, u = iv
                if t[0] >= 0 and t[1] >= 0:
                    t = (t[0] * l ** e, t[1] * u ** e)
                elif t[0] <= 0 and t[1] <= 0:
                    t = (t[1] * l ** e, t[0] * u ** e)
                else:
                    ps = (t[0] * l ** e, t[0] * u ** e, t[1] * l ** e, t[1] * u ** e)
                    t = (min(ps), max(ps))
        lo += t[0]; hi += t[1]
    return lo, hi


def box_grid(box, n=11):
    g = [np.linspace(float(l), float(u), n) for l, u in box]
    Gx, Gy, Gz = np.meshgrid(g[0], g[1], g[2], indexing="ij")
    return np.stack([Gx.ravel(), Gy.ravel(), Gz.ravel()], -1)


def f_num(poly, P):
    out = np.zeros(len(P))
    for (a, b, c), v in poly.items():
        out += float(v) * P[:, 0] ** a * P[:, 1] ** b * P[:, 2] ** c
    return out


def main():
    plans = {
        "1.672": (F(851, 3000), F(149, 3000)),
        "1.674": (F(139, 600), F(61, 600)),
    }
    for k, (wd, wp) in plans.items():
        polys = R9.polys_f(wd, wp)
        designs = R9.build_designs(wd, wp)
        sup, wpt = R9.numeric_sup(designs, F(k))
        psi = R9.psi_of(F(k) - 1)
        print(f"== κ={k} wd={wd} wp={wp} 数值 sup={sup:.7f} ψ={float(psi):.7f} "
              f"diff={sup - float(psi):+.2e} wpt={wpt}")
        for ch, poly in polys.items():
            const, lin, quad = R9.poly_linear(poly)
            print(f"  [{ch}] deg={max(sum(k) for k in poly)}")
            print(f"       terms={ {str(k): round(float(v),5) for k,v in sorted(poly.items())} }")

    # 包络松紧诊断：R8B 1.672 最劣盒
    wd, wp = plans["1.672"]
    polys = R9.polys_f(wd, wp)
    box = [(F(22021, 32768), F(11011, 16384)),
           (F(5263, 16384), F(329, 1024)),
           (F(5263, 16384), F(329, 1024))]
    print("\n== R8B 1.672 worst box (J0) 包络诊断")
    h = float(F(418, 625))
    corners = np.array([[l, m, n] for l in (0, 1) for m in (0, 1) for n in (0, 1)], dtype=float)
    for ch, poly in polys.items():
        lo, hi = iv_eval(poly, box)
        P = box_grid(box, 15)
        dm = np.maximum.reduce([
            P[:, 0] + P[:, 1] + P[:, 2],
            1 - P[:, 0] + P[:, 1] + P[:, 2],
            1 - P[:, 1] + P[:, 0] + P[:, 2],
            1 - P[:, 2] + P[:, 0] + P[:, 1]])
        Pin = P[dm <= h + 1e-12]
        C = np.array([[float(box[i][int(cc[i])]) for i in range(3)] for cc in corners])
        vc = f_num(poly, C)
        dm_c = np.maximum.reduce([C[:, 0]+C[:, 1]+C[:, 2], 1-C[:, 0]+C[:, 1]+C[:, 2],
                                   1-C[:, 1]+C[:, 0]+C[:, 2], 1-C[:, 2]+C[:, 0]+C[:, 1]])
        C_in = C[dm_c <= h + 1e-12]; vc_in = f_num(poly, C_in)
        if len(Pin) == 0 and len(C_in) == 0:
            print(f"  [{ch}] iv_hi={float(hi):.7f} n_in=0"); continue
        gmax = vin.max() if len(Pin) else float("nan")
        print(f"  [{ch}] iv_hi={float(hi):.7f} iv_lo={float(lo):.7f} "
              f"corner_max={vc_in.max():.7f} grid_max={gmax} n_in={len(Pin)}")
        print(f"       corners={np.round(vc,5).tolist()}")

    # 全局：初始盒上各 chamber 网格最大值 vs 区间包络
    print("\n== 初始盒 [0,1]^3 各 chamber 包络 vs 网格")
    top = ((F(0), F(1)), (F(0), F(1)), (F(0), F(1)))
    for ch, poly in polys.items():
        lo, hi = iv_eval(poly, top)
        P = box_grid(top, 21)
        v = f_num(poly, P)
        print(f"  [{ch}] iv_hi={float(hi):.7f} grid_max={v.max():.7f} gap={float(hi)-v.max():.2e}")


if __name__ == "__main__":
    main()
