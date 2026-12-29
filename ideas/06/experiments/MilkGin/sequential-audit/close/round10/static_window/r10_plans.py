# -*- coding: utf-8 -*-
"""R10 计划寻优 + 证书：低 κ 点（1.6675/1.668/1.6685/1.669）有理权重搜索与 R10 包络核验。

数值部分（LP/候选集 sup）只找候选，不进证书；有理数权重由 r10_core 独立 Fraction 核验。
探索性证书 max_boxes=60000；数值门限 diff≤−3e-6 才送证书（包络余量预算）。
输出 r10_plans.json。
"""
import os, sys, json, time
from fractions import Fraction as F
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_core as C10C
import r10_probe as P10

TARGETS = ["1.6675", "1.668", "1.6685", "1.669"]
DENOMS = [40, 48, 60, 72, 78, 84, 96, 108, 120, 123, 131, 132, 156, 180, 204, 228, 252, 300, 312, 390, 393, 468]
GATE_NUM = -3e-6
EXPLORE_BOXES = 60000


def snap_candidates(wd_float, wp_float):
    out = {}
    for D in DENOMS:
        wd_f = F(wd_float).limit_denominator(D)
        wp_f = F(1, 3) - wd_f
        if wp_f > 0 and wp_f.denominator <= D:
            out[(str(wd_f), str(wp_f))] = D
        wp_f = F(wp_float).limit_denominator(D)
        wd_f = F(1, 3) - wp_f
        if wd_f > 0 and wd_f.denominator <= D:
            out.setdefault((str(wd_f), str(wp_f)), D)
    return [dict(wd=a, wp=b, denom=D) for (a, b), D in out.items()]


def judge(margin, ok):
    if not ok:
        return "OPEN"
    if margin >= 1e-7:
        return "STRICT"
    if margin >= 1e-9:
        return "BORDERLINE"
    return "OPEN"


def main():
    report = {}
    for k in TARGETS:
        kappa = F(k)
        lp = P10.lp_run(kappa)
        wd, wp, other = P10.summarize(lp["nz"])
        wd_m, wp_m = float(np.mean(wd)), float(np.mean(wp))
        psi = float(C10.psi_of(kappa - 1))
        cands = snap_candidates(wd_m, wp_m)
        rows = []
        for c in cands:
            sup, wpt = C10.numeric_sup(C10.build_designs(F(c["wd"]), F(c["wp"])), kappa,
                                       ngrid=25, nface=31, nline=121)
            c["sup"] = sup; c["diff"] = sup - psi; c["wpt"] = wpt
            rows.append(c)
        rows.sort(key=lambda z: z["sup"])
        test = rows[:3]
        for fixed in [("25/78", "1/78")]:
            if not any(c["wd"] == fixed[0] and c["wp"] == fixed[1] for c in test):
                test.append(dict(wd=fixed[0], wp=fixed[1], denom=78))
        cert_rows = []
        for c in test:
            if c["diff"] > GATE_NUM:
                c["cert"] = dict(ok=False, judgment="SKIP", note="数值差超门限，未送证书")
                cert_rows.append(c)
                print(f"κ={k} wd={c['wd']} wp={c['wp']} 数值 diff={c['diff']:+.2e} SKIP", flush=True)
                continue
            t0 = time.time()
            res = C10C.certify(F(c["wd"]), F(c["wp"]), kappa, max_boxes=EXPLORE_BOXES)
            c["cert"] = dict(ok=res["ok"], margin=res["margin"], nsplit=res["nsplit"],
                              nleaf=res["nleaf"], worst_hi=res["worst_hi"], worst_ch=res["worst_ch"],
                              judgment=judge(res["margin"], res["ok"]),
                              worst_box=res["worst_box"], worst_detail=res["worst_detail"])
            c["time"] = round(time.time() - t0, 2)
            cert_rows.append(c)
            print(f"κ={k} wd={c['wd']} wp={c['wp']} 数值 sup={c['sup']:.7f} diff={c['diff']:+.2e} "
                  f"| 证书 margin={res['margin']:.2e} [{c['cert']['judgment']}] nsplit={res['nsplit']}",
                  flush=True)
        report[k] = dict(psi=psi, lp=dict(t=lp["t"], sup=lp["sup"], wd=wd, wp=wp,
                                           asym=[max(wd)-min(wd), max(wp)-min(wp)], other=other),
                         candidates=rows, cert=cert_rows)
    json.dump(report, open(os.path.join(HERE, "r10_plans.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
