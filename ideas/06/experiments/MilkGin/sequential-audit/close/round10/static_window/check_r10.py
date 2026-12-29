# -*- coding: utf-8 -*-
"""R10 入口：逐 κ 复算严格证书，逐行输出 PASS/OPEN，exit 0。

PASS = 三阶精确 Taylor + 顶点感知包络 B&B 开放队列清空且 env_margin≥1e-9（STRICT/BORDERLINE）；
OPEN = 未闭合或余量 <1e-9。证明链全部 Fraction；数值 sup 仅候选集下界，不进判定。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_core as C10C
from cert_r10 import PLANS, judge


def main():
    n_pass = n_open = 0
    for k, wd, wp, label, note, cap in PLANS:
        kappa = F(k)
        res = C10C.certify(wd, wp, kappa, max_boxes=cap)
        psi = C10.psi_of(kappa - 1)
        margin = None if res.get("margin") is None else float(res["margin"])
        j = judge(margin if margin is not None else -1, res["ok"])
        ok_pass = res["ok"] and j in ("STRICT", "BORDERLINE")
        if ok_pass:
            n_pass += 1
            print(f"PASS κ={k} wd={wd} wp={wp} U={res['worst_hi']:.7f} ψ={float(psi):.7f} "
                  f"margin={margin:.2e} nsplit={res['nsplit']} nleaf={res['nleaf']} [{j}]")
        else:
            n_open += 1
            mg = "None" if margin is None else f"{margin:.2e}"
            print(f"OPEN κ={k} wd={wd} wp={wp} ok={res['ok']} margin={mg} "
                  f"nsplit={res['nsplit']} [{j}]")
    print(f"汇总: PASS={n_pass} OPEN={n_open}")
    sys.exit(0)


if __name__ == "__main__":
    main()
