# -*- coding: utf-8 -*-
"""R10 严格证书生成：低 κ 点 + 1.669 的 6 支撑混合计划，三阶精确 Taylor + 顶点感知 B&B。

口径同 MODEL.md / R9（未改定义）。证明链全部 Fraction；数值 sup 仅候选世界集下界，不进证书。
判定：STRICT margin≥1e-7；BORDERLINE 1e-9≤margin<1e-7；OPEN 其余。
输出 cert_r10.json。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r10_common as C10
import r10_core as C10C

# κ, wd, wp, 标签, 备注, 分裂上限
PLANS = [
    ("1.6675", F(42, 131), F(5, 393), "LP 有理（候选最优）", "3wd+3wp=1", 120000),
    ("1.6675", F(25, 78), F(1, 78), "LP 有理（对照）", "3wd+3wp=1", 120000),
    ("1.668", F(25, 78), F(1, 78), "LP 有理", "3wd+3wp=1", 120000),
    ("1.6685", F(25, 78), F(1, 78), "LP 有理", "3wd+3wp=1", 120000),
    ("1.669", F(25, 78), F(1, 78), "LP 有理（R10 加厚）", "3wd+3wp=1", 120000),
    ("5/3", F(1, 3), F(0), "等式点：对角纯支（sup=ψ，无严格余量）", "3wd+3wp=1；wp=0", 8000),
]


def judge(margin, ok):
    if not ok:
        return "OPEN"
    if margin >= 1e-7:
        return "STRICT"
    if margin >= 1e-9:
        return "BORDERLINE"
    return "OPEN"


def run_one(kappa_s, wd, wp, note="", max_boxes=120000):
    kappa = F(kappa_s)
    designs = C10.build_designs(wd, wp)
    sup, wpt = C10.numeric_sup(designs, kappa, ngrid=25, nface=31, nline=121)
    res = C10C.certify(wd, wp, kappa, max_boxes=max_boxes)
    psi = C10.psi_of(kappa - 1)
    margin = None if res.get("margin") is None else F(res["margin"])
    return dict(
        kappa=kappa_s, h=str(kappa - 1), wd=str(wd), wp=str(wp), note=note,
        psi=float(psi), U_env=res.get("worst_hi"),
        env_margin=None if margin is None else float(margin),
        numeric_sup=sup, numeric_diff=sup - float(psi), wpt=wpt,
        nsplit=res["nsplit"], nleaf=res["nleaf"], ok=res["ok"],
        worst_ch=res.get("worst_ch"), worst_box=res.get("worst_box"),
        worst_detail=res.get("worst_detail"),
        judgment=judge(float(margin) if margin is not None else -1, res["ok"]),
    )


def main():
    out = {"plans": []}
    for k, wd, wp, label, note, cap in PLANS:
        t0 = time.time()
        rec = run_one(k, wd, wp, note, max_boxes=cap)
        rec["label"] = label
        rec["time"] = round(time.time() - t0, 2)
        out["plans"].append(rec)
        u = "None" if rec["U_env"] is None else f"{rec['U_env']:.7f}"
        mg = "None" if rec["env_margin"] is None else f"{rec['env_margin']:.2e}"
        print(f"{k} {label}: {rec['judgment']} U={u} ψ={rec['psi']:.7f} "
              f"margin={mg} nsplit={rec['nsplit']} sup={rec['numeric_sup']:.7f}",
              flush=True)
    json.dump(out, open(os.path.join(HERE, "cert_r10.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
