# -*- coding: utf-8 -*-
"""R9 入口：逐 κ 复算严格证书，逐行输出 PASS/OPEN，exit 0。

PASS = Taylor 中心 + 可行域顶点感知包络 B&B 开放队列清空且 env_margin≥1e-7（STRICT）；
BORDERLINE/OPEN 另列。证明链全部 Fraction；数值 sup 仅候选集下界，不进判定。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import cert_core as C
from cert_r9 import PLANS, judge


def main():
    n_pass = n_open = 0
    for k, wd, wp, label, note in PLANS:
        kappa = F(k)
        res = C.certify(wd, wp, kappa, mode="taylor", max_boxes=300000)
        psi = R9.psi_of(kappa - 1)
        margin = None if res.get("margin") is None else float(res["margin"])
        j = judge(margin if margin is not None else -1, res["ok"])
        if j == "STRICT":
            n_pass += 1
            print(f"PASS κ={k} wd={wd} wp={wp} U={res['worst_hi']:.7f} ψ={float(psi):.7f} "
                  f"margin={margin:.2e} nsplit={res['nsplit']} nleaf={res['nleaf']} [{j}]")
        else:
            n_open += 1
            print(f"OPEN κ={k} wd={wd} wp={wp} ok={res['ok']} margin={margin} "
                  f"nsplit={res['nsplit']} [{j}]")
    print(f"汇总: PASS={n_pass} OPEN={n_open}")
    sys.exit(0)


if __name__ == "__main__":
    main()
