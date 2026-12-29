# -*- coding: utf-8 -*-
"""R12 任务(b) 上界侧：等式点 h=2/3 对角计划非严格全域 B&B 尝试（sup f ≤ 25/81）。

独立于证明链主体运行；结果写入 r12_upper.json。非严格闭盒判据 hi ≤ ψ。
等式点活跃世界取等号，Taylor3 外包络在其邻域余量 ≈0，B&B 通常无法在盒上限内闭合；
本脚本如实记录状态、盒数、最劣外包络与开放盒数，不把 OPEN 记作已证。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
import r12_common as C12
import r12_kkt as K12

CAP = int(os.environ.get("R12_UPPER_CAP", "4000"))


def main():
    t0 = time.time()
    res = K12.upper_bnb_attempt(max_boxes=CAP)
    res["elapsed_s"] = round(time.time() - t0, 2)
    res["psi"] = str(C12.psi_of(F(2, 3)))
    res["note"] = ("对角纯支计划 wd=1/3, wp=0；目标非严格 sup f ≤ 25/81（F 单位）。"
                    "若 ok=False，全域上界仍未闭合，需 KKT 活跃集精确分类（见 RESULT.md 缺口）。")
    json.dump(res, open(os.path.join(HERE, "r12_upper.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)
    print(f"upper B&B ok={res['ok']} nsplit={res['nsplit']} nleaf={res['nleaf']} "
          f"worst_hi={res['worst_hi']} open={res['open_boxes']} t={res['elapsed_s']}s")


if __name__ == "__main__":
    main()
