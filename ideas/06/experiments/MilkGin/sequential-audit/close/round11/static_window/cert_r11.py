# -*- coding: utf-8 -*-
"""R11 严格证书生成：低 κ 点 + 1.669 的 6 支撑混合计划，三阶精确 Taylor 外包围 B&B。

口径同 MODEL.md / R10（未改定义）。证明链全部 Fraction；数值 sup 仅候选世界集下界，不进证书。
判定（外包围 env_hi）：STRICT env_margin≥1e-7；BORDERLINE 1e-9≤margin<1e-7；OPEN 其余。
vert_hi 为可行顶点精确上界（诊断；内部驻点未枚举前不升级为证书判定）。
输出 cert_r11.json。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r11_common as C11
import r11_core as C11C

# κ, wd, wp, 标签, 备注, 分裂上限（R10 基线 120000；探索候选 30000）
PLANS = [
    ("1.6675", F(42, 131), F(5, 393), "LP 有理（R10 最优）", "3wd+3wp=1", 120000),
    ("1.6675", F(25, 78), F(1, 78), "LP 有理（对照）", "3wd+3wp=1", 120000),
    ("1.6675", F(76, 237), F(1, 79), "LP 有理候选", "3wd+3wp=1", 30000),
    ("1.668", F(19, 60), F(1, 60), "LP 有理（R11 新闭合 STRICT）", "3wd+3wp=1", 120000),
    ("1.668", F(25, 78), F(1, 78), "LP 有理（R10 对照）", "3wd+3wp=1", 120000),
    ("1.6685", F(25, 78), F(1, 78), "LP 有理（R10）", "3wd+3wp=1", 120000),
    ("1.669", F(149, 465), F(2, 155), "LP 有理（R11 加厚）", "3wd+3wp=1", 30000),
    ("1.669", F(25, 78), F(1, 78), "LP 有理（R10 对照）", "3wd+3wp=1", 120000),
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
    designs = C11.build_designs(wd, wp)
    sup, wpt = C11.numeric_sup(designs, kappa, ngrid=25, nface=31, nline=121)
    res = C11C.certify(wd, wp, kappa, max_boxes=max_boxes)
    psi = C11.psi_of(kappa - 1)
    margin = None if res.get("margin") is None else F(res["margin"])
    return dict(
        kappa=kappa_s, h=str(kappa - 1), wd=str(wd), wp=str(wp), note=note,
        psi=float(psi), U_env=res.get("worst_hi"), vert_hi=res.get("vert_hi"),
        env_margin=None if margin is None else float(margin),
        vert_margin=res.get("vert_margin"),
        numeric_sup=sup, numeric_diff=sup - float(psi), wpt=wpt,
        nsplit=res["nsplit"], nleaf=res["nleaf"], ok=res["ok"],
        worst_ch=res.get("worst_ch"), worst_box=res.get("worst_box"),
        worst_detail=res.get("worst_detail"), vert_info=res.get("vert_info"),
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
        vm = "None" if rec["vert_margin"] is None else f"{rec['vert_margin']:.2e}"
        print(f"{k} {label}: {rec['judgment']} U={u} ψ={rec['psi']:.7f} "
              f"env_margin={mg} vert_margin={vm} nsplit={rec['nsplit']} "
              f"sup={rec['numeric_sup']:.7f}", flush=True)
    json.dump(out, open(os.path.join(HERE, "cert_r11.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
