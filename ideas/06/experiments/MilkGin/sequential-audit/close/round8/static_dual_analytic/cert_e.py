# -*- coding: utf-8 -*-
"""R8 区间 E−L 松弛判定：在 Krawczyk 盒上区间扩张 960 策略，分类 slack / active-tie。

盒 X 取自 krawczyk_coverage.json；h 取退化点（区间连续性未覆盖处）。
Llo = 中心 L（紧策略按 KKT 取等，不靠余量判定）。
"""
import os, sys, json
import numpy as np

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, EXP)
import policy_E as pe  # noqa: E402
import fast_eval  # noqa: E402
from ivutil import IV, iev  # noqa: E402
import kkt_mu  # noqa: E402

h, t, q0, q = pe.h, pe.t, pe.q0, pe.q


def interval_eval(x, r, hf):
    X = [IV(x[k] - r[k], x[k] + r[k]) for k in range(3)]
    subs = {h: IV(hf, hf), t: X[0], q0: X[1], q: X[2]}
    res = []
    for d, rule, e in pe.all_E():
        iv = iev(e, subs)
        res.append((d, rule, float(iv.lo), float(iv.hi)))
    return res


def main():
    cov = json.load(open(os.path.join(os.path.dirname(__file__), "krawczyk_coverage.json"), encoding="utf-8"))
    out = {}
    Es = pe.all_E()
    for regime, pts in cov["points"].items():
        out[regime] = {}
        for hk, rec in pts.items():
            if not rec.get("inclusion"):
                continue
            hf = float(hk)
            x4 = rec["root"]; x = x4[:3]
            r = rec["radius"]
            fam = fast_eval.optimize(hf)
            Lc = fam["L"]
            ev = interval_eval(x, r, hf)
            ev.sort(key=lambda z: z[2])
            tight = [[list(d), list(rule)] for d, rule, lo, hi in ev[:8]]
            slack = [lo - Lc for _, _, lo, _ in ev[6:]]
            n_slack = sum(1 for s in slack if s >= 0)
            out[regime][hk] = dict(
                h=hf, L=Lc, n=len(ev), n_slack_cert=n_slack, n_tight=6,
                tight=tight, min_slack=float(min(slack)), median_slack=float(np.median(slack)),
                box=[[str(IV(x[k] - r[k], x[k] + r[k]).lo), str(IV(x[k] - r[k], x[k] + r[k]).hi)] for k in range(3)])
            print(f"[{regime}] h={hk}: L={Lc:.6f} slack={n_slack}/{len(ev)-6} "
                  f"min_slack={min(slack):.4f} median={np.median(slack):.4f}")
    here = os.path.dirname(os.path.abspath(__file__))
    json.dump(out, open(os.path.join(here, "cert_e.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)


if __name__ == "__main__":
    main()
