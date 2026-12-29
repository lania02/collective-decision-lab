# -*- coding: utf-8 -*-
"""解码 kink_lp_out.json：非零权重 -> (design, rule)，核对结构。"""
import os, sys, itertools, json
HERE = os.path.dirname(os.path.abspath(__file__))
LEAD = os.path.normpath(os.path.join(HERE, "..", "lead_check"))
sys.path.insert(0, LEAD)

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
IDX = []
for dg in DESIGNS:
    n_out = 3 if dg[0] == dg[1] else 4
    for rule in itertools.product(range(4), repeat=n_out):
        IDX.append((dg, rule))

out = json.load(open(os.path.join(LEAD, "kink_lp_out.json"), encoding="utf-8"))
for k, rec in out.items():
    x = rec["x"]
    nz = [(i, IDX[i], round(float(v), 6)) for i, v in enumerate(x) if abs(v) > 1e-9]
    print(f"=== κ={k} t={rec['t']:.6f} sup={rec['sup']:.6f} n_nz={len(nz)}")
    for i, (dg, rule), w in nz:
        print(f"   idx={i:3d} dg={dg} rule={rule} w={w}")
