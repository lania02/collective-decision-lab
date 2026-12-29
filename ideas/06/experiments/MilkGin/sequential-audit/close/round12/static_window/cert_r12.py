# -*- coding: utf-8 -*-
"""R12 严格证书生成：复算 R11 基线点 + 低 κ 下探 + R12b 新 STRICT 点 1.6674。

口径同 MODEL.md / R11（未改定义）。证明链全部 Fraction；数值 sup 仅候选世界集下界，不进证书。
判定（外包围 env_hi）：STRICT env_margin≥1e-7；BORDERLINE 1e-9≤margin<1e-7；OPEN 其余。
vert_hi 为可行顶点精确上界（诊断；内部/面内驻点未枚举前不升级为证书判定）。
输出 cert_r12.json。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "close", "round9", "static_window"))
import r12_common as C12
import r12_core as C12C

# κ, wd, wp, 标签, 备注, 分裂上限
PLANS = [
    # R12b 新 STRICT 点（收敛切平面 LP 支撑的 S3 对称平均后有理化）
    ("1.6674", F(28, 85), F(1, 255), "R12b 1.6674 STRICT（收敛 LP 对称平均）", "3wd+3wp=1", 5000),
    # 1.6670 / 1.6672 / 1.6673 的 STRICT 证书见 r12_tighten_16674.py 生成的
    # cert_r12_1670.json / cert_r12_16672.json / cert_r12_16673.json（最大堆补叶至 margin≥1e-7）
    # R11 基线复算（BORDERLINE 1.6675 三点）
    ("1.6675", F(42, 131), F(5, 393), "R11 最优有理复算", "3wd+3wp=1", 120000),
    ("1.6675", F(25, 78), F(1, 78), "R11 对照复算", "3wd+3wp=1", 120000),
    ("1.6675", F(76, 237), F(1, 79), "R11 候选复算", "3wd+3wp=1", 30000),
    # R11 基线复算（STRICT）
    ("1.668", F(19, 60), F(1, 60), "R11 新闭合 STRICT 复算", "3wd+3wp=1", 120000),
    ("1.668", F(25, 78), F(1, 78), "R11 对照复算", "3wd+3wp=1", 120000),
    ("1.6685", F(25, 78), F(1, 78), "R10/R11 STRICT 复算", "3wd+3wp=1", 120000),
    ("1.669", F(149, 465), F(2, 155), "R11 加厚 STRICT 复算", "3wd+3wp=1", 30000),
    ("1.669", F(25, 78), F(1, 78), "R10/R11 STRICT 复算", "3wd+3wp=1", 120000),
    # R12 低 κ 尝试（交叉点以下；预期 OPEN，数值探针定位见 r12_probe.json）
    ("1.667", F(76, 237), F(1, 79), "R12 下探尝试", "3wd+3wp=1", 2000),
    ("1.667", F(25, 78), F(1, 78), "R12 下探对照", "3wd+3wp=1", 2000),
    ("1.6668", F(76, 237), F(1, 79), "R12 下探尝试", "3wd+3wp=1", 2000),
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
    designs = C12.build_designs(wd, wp)
    sup, wpt = C12.numeric_sup(designs, kappa, ngrid=25, nface=31, nline=121)
    res = C12C.certify(wd, wp, kappa, max_boxes=max_boxes)
    psi = C12.psi_of(kappa - 1)
    margin = None if res.get("margin") is None else F(res["margin"])
    return dict(
        kappa=kappa_s, h=str(kappa - 1), wd=str(wd), wp=str(wp), note=note,
        psi=float(psi), U_env=res.get("worst_hi"), vert_hi=res.get("vert_hi"),
        env_margin=None if margin is None else float(margin),
        vert_margin=res.get("vert_margin"),
        numeric_sup=sup, numeric_diff=sup - float(psi), wpt=wpt,
        nsplit=res["nsplit"], nleaf=res["nleaf"], ok=res["ok"],
        worst_ch=res.get("worst_ch"), worst_mode=res.get("worst_mode"),
        worst_box=res.get("worst_box"), worst_detail=res.get("worst_detail"),
        vert_info=res.get("vert_info"),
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
    json.dump(out, open(os.path.join(HERE, "cert_r12.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
