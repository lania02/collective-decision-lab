# -*- coding: utf-8 -*-
"""R11 入口：逐 κ 复算严格证书，逐行输出 PASS/OPEN，exit 0。

PASS = 三阶精确 Taylor 外包围 B&B 开放队列清空且 env_margin≥1e-9（STRICT/BORDERLINE）；
OPEN = 未闭合或余量 <1e-9。证明链全部 Fraction；数值 sup 仅候选集下界，不进判定。
vert_hi（可行顶点精确上界）为诊断列，不参与 PASS/OPEN 判定。
"""
import os, sys
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r11_common as C11
import r11_core as C11C
from cert_r11 import PLANS, judge


def main():
    n_pass = n_open = 0
    for k, wd, wp, label, note, cap in PLANS:
        kappa = F(k)
        res = C11C.certify(wd, wp, kappa, max_boxes=cap)
        psi = C11.psi_of(kappa - 1)
        margin = None if res.get("margin") is None else float(res["margin"])
        j = judge(margin if margin is not None else -1, res["ok"])
        ok_pass = res["ok"] and j in ("STRICT", "BORDERLINE")
        if ok_pass:
            n_pass += 1
            vm = "None" if res.get("vert_margin") is None else f"{res['vert_margin']:.2e}"
            print(f"PASS κ={k} wd={wd} wp={wp} U={res['worst_hi']:.7f} ψ={float(psi):.7f} "
                  f"env_margin={margin:.2e} vert_margin={vm} "
                  f"nsplit={res['nsplit']} nleaf={res['nleaf']} [{j}]")
        else:
            n_open += 1
            mg = "None" if margin is None else f"{margin:.2e}"
            vm = "None" if res.get("vert_margin") is None else f"{res['vert_margin']:.2e}"
            print(f"OPEN κ={k} wd={wd} wp={wp} ok={res['ok']} env_margin={mg} "
                  f"vert_margin={vm} nsplit={res['nsplit']} [{j}]")
    print(f"汇总: PASS={n_pass} OPEN={n_open}")
    sys.exit(0)


if __name__ == "__main__":
    main()
