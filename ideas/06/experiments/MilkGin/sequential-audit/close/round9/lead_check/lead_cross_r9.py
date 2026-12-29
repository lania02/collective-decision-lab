# -*- coding: utf-8 -*-
"""lead_check R9：细网格定位全混合静态 sup 与 cψ 的数值交叉点（仅数值，不作证书）。"""
import sys, os, json
import numpy as np
R8 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "round8", "lead_check")
sys.path.insert(0, R8)
import kink_lp as K

out = {}
for k in [1.666, 1.667, 1.668, 1.669, 1.670, 1.671]:
    r = K.run(k, ngrid=21, nface=29, nline=101, iters=25)
    h = k - 1
    psi = 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81
    print(f"== kappa={k}: t={r['t']:.9f} sup={r['sup']:.9f} psi={psi:.9f} diff={r['sup']-psi:+.3e}", flush=True)
    r["psi"] = psi; r["diff"] = r["sup"] - psi
    out[str(k)] = r
json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "lead_cross_r9.json"), "w"))
print("DONE")