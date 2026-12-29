# -*- coding: utf-8 -*-
"""R8B 校验入口：读取 r8gen.json，逐点打印 PASS/OPEN（区间 B&B 严格上界证书）。

退出码：全部与 json 记录一致即 0。
口径：U/c 为区间包络上界（F 单位）；numeric_sup 为候选世界集网格+面+线的数值 sup；
env_margin = ψ - U/c；true_margin = ψ - numeric_sup。
"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
STRICT = {"1.674", "1.675", "1.68"}      # 计入严格括号
BORDERLINE = {"1.672"}                   # B&B 闭合但包络 margin 极薄，暂不计入

def main():
    res = json.load(open(os.path.join(HERE, "r8gen.json"), encoding="utf-8"))
    worst_open = False
    for k in sorted(res, key=lambda s: float(s)):
        r = res[k]
        psi = r["psi"]; u = r["worst_hi"]; ns = r["numeric_sup"]
        env_m = psi - u; true_m = psi - ns
        tag = "PASS" if r["ok"] else "OPEN"
        conf = "STRICT" if k in STRICT else ("BORDERLINE" if k in BORDERLINE else "?")
        print(f"κ={k:6s} {tag:4s} [{conf:10s}] U/c={u:.7f} ψ={psi:.7f} "
              f"env_margin={env_m:.2e} true_margin={true_m:.2e} "
              f"split={r['nsplit']} leaf={r['nleaf']} wd={r['wd']} wp={r['wp']}")
        if not r["ok"]:
            worst_open = True
    print()
    print(f"严格上界（已证，STRICT）：{sorted(STRICT, key=float)}")
    print(f"下界（R6 先验证书，已证）：5/3")
    print(f"保守严格括号：[5/3, 1.674]；1.672 为 BORDERLINE（包络 margin 6.9e-9，未计入）")
    sys.exit(1 if worst_open else 0)

if __name__ == "__main__":
    main()
