# -*- coding: utf-8 -*-
"""R8B：在 1.672 重跑 kink LP（本地副本，不写 lead_check），解码 6 支撑权重，供 B&B。"""
import os, sys, itertools, json
HERE = os.path.dirname(os.path.abspath(__file__))
LEAD = os.path.normpath(os.path.join(HERE, "..", "lead_check"))
sys.path.insert(0, LEAD)
import probe_static_full2 as P2  # noqa: E402

DESIGNS = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
IDX = []
for dg in DESIGNS:
    n_out = 3 if dg[0] == dg[1] else 4
    for rule in itertools.product(range(4), repeat=n_out):
        IDX.append((dg, rule))

rec = P2.solve(1.672, iters=30, verbose=True)
x = rec["x"]
nz = [(i, IDX[i], v) for i, v in enumerate(x) if abs(v) > 1e-9]
print("Fs_low=%.7f Fs_est=%.7f worst=%s" % (rec["Fs_low"], rec["Fs_est"], rec["worst_pt"]))
for i, (dg, rule), v in nz:
    print(f"  idx={i} dg={dg} rule={rule} w={v:.9f}")
json.dump(dict(Fs_low=rec["Fs_low"], Fs_est=rec["Fs_est"], worst=rec["worst_pt"],
               x=x, nz=[[i, list(dg), list(rule), v] for i, (dg, rule), v in nz]),
          open(os.path.join(HERE, "lp1672.json"), "w"), indent=1)
