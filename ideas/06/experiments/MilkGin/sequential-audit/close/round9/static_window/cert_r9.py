# -*- coding: utf-8 -*-
"""R9 严格证书生成：6 个 κ 点的 6 支撑混合计划，Taylor 中心 + 可行域顶点感知包络 B&B。

口径同 MODEL.md / R8（未改定义）。证明链全部 Fraction；数值 sup 仅候选世界集下界，不进证书。
输出 cert_r9.json；判定：STRICT margin≥1e-7；BORDERLINE 1e-9≤margin<1e-7；OPEN 其余。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import cert_core as C

# κ, wd, wp, 标签, 备注
PLANS = [
    ("1.669", F(25, 78), F(1, 78), "LP 有理", "3wd+3wp=1"),
    ("1.67", F(12, 41), F(5, 123), "LP 有理", "3wd+3wp=1"),
    ("1.672", F(7, 24), F(1, 24), "LP 有理", "3wd+3wp=1；分母 24"),
    ("1.674", F(36, 139), F(31, 417), "LP 有理", "3wd+3wp=1"),
    ("1.675", F(8, 31), F(7, 93), "LP 有理", "3wd+3wp=1"),
    ("1.68", F(11, 114), F(9, 38), "LP 有理", "3wd+3wp=1"),
]

# 仅对照（不计入证书）：R8B 1.672 计划
COMPARE = [("1.672", F(851, 3000), F(149, 3000), "R8B 旧计划")]


def judge(margin, ok):
    if not ok:
        return "OPEN"
    if margin >= 1e-7:
        return "STRICT"
    if margin >= 1e-9:
        return "BORDERLINE"
    return "OPEN"


def run_one(kappa_s, wd, wp, note=""):
    kappa = F(kappa_s)
    designs = R9.build_designs(wd, wp)
    sup, wpt = R9.numeric_sup(designs, kappa, ngrid=25, nface=31, nline=121)
    res = C.certify(wd, wp, kappa, mode="taylor", max_boxes=300000)
    psi = R9.psi_of(kappa - 1)
    margin = None if res.get("margin") is None else F(res["margin"])
    rec = dict(
        kappa=kappa_s, h=str(kappa - 1), wd=str(wd), wp=str(wp), note=note,
        psi=float(psi), U_env=res.get("worst_hi"),
        env_margin=None if margin is None else float(margin),
        numeric_sup=sup, numeric_diff=sup - float(psi), wpt=wpt,
        nsplit=res["nsplit"], nleaf=res["nleaf"], ok=res["ok"],
        worst_ch=res.get("worst_ch"), worst_box=res.get("worst_box"),
        worst_detail=res.get("worst_detail"),
        judgment=judge(float(margin) if margin is not None else -1, res["ok"]),
    )
    return rec


def main():
    out = {"plans": [], "compare": []}
    for k, wd, wp, label, note in PLANS:
        t0 = time.time()
        rec = run_one(k, wd, wp, note)
        rec["label"] = label
        rec["time"] = round(time.time() - t0, 2)
        out["plans"].append(rec)
        print(f"{k} {label}: {rec['judgment']} U={rec['U_env']:.7f} ψ={rec['psi']:.7f} "
              f"margin={rec['env_margin']:.2e} nsplit={rec['nsplit']} sup={rec['numeric_sup']:.7f}",
              flush=True)
    for k, wd, wp, label in COMPARE:
        rec = run_one(k, wd, wp, "对照，不计入证书")
        rec["label"] = label
        out["compare"].append(rec)
        print(f"[对照] {k} {label}: margin={rec['env_margin']:.2e} nsplit={rec['nsplit']}",
              flush=True)
    json.dump(out, open(os.path.join(HERE, "cert_r9.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
