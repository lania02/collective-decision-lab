# -*- coding: utf-8 -*-
"""诊断最劣盒：宽度/中心/角点精确值/Taylor 分解/可行域贴边情况。"""
import os, sys, itertools
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import cert_core as C

PLANS = {
    "1.669": (F(25, 78), F(1, 78)),
    "1.67": (F(12, 41), F(5, 123)),
    "1.672": (F(7, 24), F(1, 24)),
}


def dmax(r):
    d = [r[0]+r[1]+r[2], 1-r[0]+r[1]+r[2], 1-r[1]+r[0]+r[2], 1-r[2]+r[0]+r[1]]
    return max(d), d


def main():
    targets = sys.argv[1:] or ["1.669"]
    for k in targets:
        wd, wp = PLANS[k]
        res = C.certify(wd, wp, F(k), mode="taylor", max_boxes=300000)
        print(f"\n== κ={k} ok={res['ok']} split={res['nsplit']} worst={res['worst_hi']} "
              f"ψ={res['psi']} margin={res['margin']:.2e} ch={res['worst_ch']}")
        if not res["worst_box"]:
            continue
        box = tuple((F(a), F(b)) for a, b in res["worst_box"])
        poly = R9.polys_f(wd, wp)[res["worst_ch"]]
        w = [u - l for l, u in box]
        c = [(l + u) / 2 for l, u in box]
        print(f"  盒宽={[float(x) for x in w]} 中心={[float(x) for x in c]}")
        print(f"  Taylor detail: {res['worst_detail']}")
        # 角点精确值
        corners = [tuple(F(x) for x in pt) for pt in itertools.product(
            *[[iv[0], iv[1]] for iv in box])]
        for pt in corners:
            fv = R9.peval(poly, pt)
            dm, dd = dmax(pt)
            print(f"    r={[float(x) for x in pt]} f={float(fv):.7f} dmax={float(dm):.4f} "
                  f"inD={dm <= F(k)}")
        fc = R9.peval(poly, c)
        dm, dd = dmax(c)
        print(f"    中心 f={float(fc):.7f} dmax={float(dm):.4f} inD={dm <= F(k)}")


if __name__ == "__main__":
    main()
