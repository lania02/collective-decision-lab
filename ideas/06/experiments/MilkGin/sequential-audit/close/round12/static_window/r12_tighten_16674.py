# -*- coding: utf-8 -*-
"""R12b/R12c：沿最大堆补叶，把静态 ψ 窗口右端下探点推到 STRICT。

默认 1.6674：候选设计权取 1.6674 切平面收敛支撑的 S3 对称平均后有理化，
  wd = 28/85 = 0.3294117647，wp = 1/255 = 0.0039215686，margin≈1.3853e-7。
（更早误用未收敛对称 LP 权重 513/1600, 61/4800，其 6000 叶上界高于 ψ 1.25e-6，
说明该 6 支撑计划在 1.6674 不可行；现改用收敛 LP 的对称平均。）
同脚本用参数已复证 1.6670（wd=3160/9547, wp=67/28641, margin≈1.6281e-7），
以及 1.6673（margin≈2.0678e-7）、1.6672（margin≈2.5404e-7）；证书分别写
cert_r12_16674.json、cert_r12_1670.json、cert_r12_16673.json、cert_r12_16672.json。
判据：保留所有闭叶上界最大堆，分裂最劣叶，直到 ψ−worst_hi ≥ target_margin
（默认 1e-7）或叶数超 max_leaves。证明链全部 Fraction。

入口：python r12_tighten_16674.py [max_leaves [kappa wd wp out_name]]
输出（默认）：cert_r12_16674.json
"""
import os
import sys
import json
import time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import r12_tighten as T  # noqa: E402

KAPPA = F(8337, 5000)  # 1.6674
WD = F(28, 85)
WP = F(1, 255)


def main():
    # 默认：1.6674, wd=28/85, wp=1/255；可选：max_leaves kappa wd wp out_name
    args = sys.argv[1:]
    if len(args) >= 4:
        cap = int(args[0]); kappa = F(args[1]); wd = F(args[2]); wp = F(args[3])
        outname = args[4] if len(args) >= 5 else "cert_r12_tighten_custom.json"
    else:
        cap = int(args[0]) if args else 2000
        kappa, wd, wp, outname = KAPPA, WD, WP, "cert_r12_16674.json"
    t0 = time.time()
    res = T.tighten(kappa, wd, wp, target_margin=F(1, 10 ** 7), max_leaves=cap)
    res["kappa"] = str(kappa)
    res["h"] = str(kappa - 1)
    res["wd"] = str(wd)
    res["wp"] = str(wp)
    res["elapsed_sec"] = round(time.time() - t0, 2)
    res["note"] = "R12b 最大堆补叶；Fraction 证明链；输出为严格证书"
    path = os.path.join(HERE, outname)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(res, f, ensure_ascii=False, indent=1)
    print(json.dumps(res, ensure_ascii=False, indent=1))
    if not res.get("ok"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()