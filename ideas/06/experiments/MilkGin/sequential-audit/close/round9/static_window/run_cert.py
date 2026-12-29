# -*- coding: utf-8 -*-
"""R9 证书批跑：逐 κ × 权重计划 × 包络模式，输出严格判定（诊断入口）。"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cert_core as C

PLANS = {
    "1.669": [("LP 25/78,1/78", F(25, 78), F(1, 78))],
    "1.67":  [("LP 12/41,5/123", F(12, 41), F(5, 123))],
    "1.672": [("R8B 851/3000,149/3000", F(851, 3000), F(149, 3000)),
              ("LP 7/24,1/24", F(7, 24), F(1, 24))],
    "1.674": [("LP 36/139,31/417", F(36, 139), F(31, 417))],
    "1.675": [("LP 8/31,7/93", F(8, 31), F(7, 93))],
    "1.68":  [("LP 11/114,9/38", F(11, 114), F(9, 38))],
}

if __name__ == "__main__":
    targets = sys.argv[1:] or list(PLANS.keys())
    modes = sys.argv[2:] or ["taylor"]
    out = {}
    for k in targets:
        for name, wd, wp in PLANS[k]:
            for mode in modes:
                t0 = time.time()
                res = C.certify(wd, wp, F(k), mode=mode, max_boxes=300000)
                dt = time.time() - t0
                res["time"] = round(dt, 2)
                res["wd"] = str(wd); res["wp"] = str(wp); res["plan"] = name
                print(f"κ={k} [{mode:9s}] {name}: ok={res['ok']} split={res['nsplit']} "
                      f"leaf={res['nleaf']} worst={res.get('worst_hi')} "
                      f"margin={res.get('margin')} open={res.get('open_boxes')} {dt:.1f}s",
                      flush=True)
                out[f"{k}|{name}|{mode}"] = res
    json.dump(out, open(os.path.join(HERE, "cert_r9_diag.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)
