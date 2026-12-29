# -*- coding: utf-8 -*-
"""诊断（非证书）：R10 三阶 Taylor 包络 vs R9 包络，逐点对比 margin/分裂/最劣盒。"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_core as C10C
import cert_core as C9

PLANS = [
    ("1.669", F(25, 78), F(1, 78)),
    ("1.67", F(12, 41), F(5, 123)),
    ("1.672", F(7, 24), F(1, 24)),
    ("1.674", F(36, 139), F(31, 417)),
    ("1.675", F(8, 31), F(7, 93)),
    ("1.68", F(11, 114), F(9, 38)),
]

out = []
for k, wd, wp in PLANS:
    kappa = F(k)
    t0 = time.time()
    r10 = C10C.certify(wd, wp, kappa)
    t1 = time.time() - t0
    t0 = time.time()
    r9 = C9.certify(wd, wp, kappa, mode="taylor")
    t2 = time.time() - t0
    psi = C10.psi_of(kappa - 1)
    print(f"κ={k}: R10 margin={r10['margin']:.3e} nsplit={r10['nsplit']} nleaf={r10['nleaf']} "
          f"({t1:.1f}s) | R9 margin={r9['margin']:.3e} nsplit={r9['nsplit']} nleaf={r9['nleaf']} "
          f"({t2:.1f}s) | ψ={float(psi):.7f}")
    out.append(dict(k=k, wd=str(wd), wp=str(wp),
                    r10=dict(margin=r10["margin"], nsplit=r10["nsplit"], nleaf=r10["nleaf"],
                             worst_hi=r10["worst_hi"], worst_ch=r10["worst_ch"],
                             worst_box=r10["worst_box"]),
                    r9=dict(margin=r9["margin"], nsplit=r9["nsplit"], nleaf=r9["nleaf"],
                            worst_hi=r9["worst_hi"], worst_ch=r9["worst_ch"]),
                    psi=float(psi)))
json.dump(out, open(os.path.join(HERE, "r10_compare.json"), "w", encoding="utf-8"),
          ensure_ascii=False, indent=1)
