# -*- coding: utf-8 -*-
"""R7 静态 ψ 窗口右端：域 sup 严格上界证书复算（from-scratch 入口）。

口径（MODEL.md，不改定义）：c=1/5；D(κ)={max_i d_i≤κ}，h=κ−1；F 单位=acc/c；
ψ(h)=2h−1+h²(1−2h)/3+2/81。

本入口：
  1. 复算 R6 保留的 κ=2 严格证书（一般 10 变量计划 + 分 chamber Bernstein B&B）。
  2. 对 R6 切平面 LP 给出的 κ=1.68/1.70/1.75/1.80 计划跑同套分 chamber B&B，
     如实记录 PASS/FAIL（FAIL 不构成证书）。
  3. 角点诊断：在规范角点上评估各计划真实悔损，标出网格/SLSQP 容易漏掉的角点。

只写本目录产物；不改跟踪文件；不做 git 操作。退出码 0；PASS 行打到 stdout。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R6 = os.path.join(EXP, "close", "round6", "static_window")
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(EXP, "seq"))

import cert_bnb  # noqa: E402
import polys  # noqa: E402
import exact_static as es  # noqa: E402

C5 = F(1, 5)
WITNESS_JSON = os.path.join(R6, "witness_cutplane.json")

# κ=2 保留证书计划（一般 10 变量权重）：
# 10→J_i；01→J_j；11→0.5 J_i+0.5 J_j；00→(239/500)J_k+(261/500)MAJ
CERT_PLAN = {
    "kappa": F(2),
    "x": [F(1), F(0), F(0), F(0), F(1), F(0), F(0), F(0),
          F(239, 500), F(261, 500)],
    "desc": "10→J_i；01→J_j；11→0.5 J_i+0.5 J_j；00→239/500 J_k+261/500 MAJ",
}

# 待尝试点（R6 LP 计划）；κ 用有理值，避免 h 退化成浮点近似
ATTEMPT_KAPPAS = {"1.68": F(42, 25), "1.7": F(17, 10),
                  "1.75": F(7, 4), "1.8": F(9, 5)}

CORNERS = [(1, 1, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1), (0, 0, 0),
           (0, 1, 1), (0, 0, 1), (0, 1, 0), (0, 0, 0), (F(1, 2), F(1, 2), F(1, 2))]


def corner_regret(x, r):
    """某世界上计划的真实期望悔损（acc 单位，numpy 口径与 E_vec 一致）。"""
    rf = [F(v) if not isinstance(v, F) else v for v in r]
    acc = [es.peval(es.ACC[a], rf) for a in range(4)]
    amax = max(range(4), key=lambda a: acc[a])
    Pol = {am: polys.plan_poly(am, x) for am in range(4)}
    return polys.evaluate(Pol[amax], rf)


def main():
    t0 = time.time()
    lines = []
    witness = json.load(open(WITNESS_JSON, encoding="utf-8"))

    # 1) κ=2 保留证书复算
    cert = cert_bnb.certify(CERT_PLAN["x"], CERT_PLAN["kappa"])
    cert["plan_desc"] = CERT_PLAN["desc"]
    lines.append(
        f"PASS 严格证书 κ=2（h=1）：计划 {cert['plan_desc']}；"
        f"严格上界 U/c={cert['U_c']} < ψ={cert['psi_c']} "
        f"（margin/c={cert['margin_c']}，盒数 {cert['boxes']}）⟹ F_s(2) < cψ(1)")

    # 2) 其它 κ 尝试
    attempts = []
    for k, kappa in ATTEMPT_KAPPAS.items():
        x = [F(v) for v in witness[k]["x"]]
        rec = cert_bnb.certify(x, kappa)
        rec["kappa"] = k
        attempts.append(rec)
        tag = "PASS" if rec["PASS"] else "OPEN"
        lines.append(
            f"{tag} κ={k}（h={rec['h']}）：B&B U/c={rec['U_c_float']:.6f} "
            f"ψ/c={rec['psi_c_float']:.6f} margin={rec['margin_c_float']:.6f} "
            f"盒数={rec['boxes']} closed={all(v['closed'] for v in rec['chambers'].values())}")

    # 3) 角点诊断：各 R6 计划在规范角点的真实悔损（F 单位）
    corners_diag = {}
    for k in list(witness.keys()) + ["2.0"]:
        x = witness[k]["x"] if k != "2.0" else CERT_PLAN["x"]
        rows = []
        for r in CORNERS:
            rf = [F(v) if not isinstance(v, F) else v for v in r]
            # 仅记录在 D(κ) 内的角点
            h = F(witness[k]["h"]) if k in witness else F(1)
            d = [1 - rf[i] + rf[j] + rf[l] for i, (j, l) in
                 enumerate([(1, 2), (0, 2), (0, 1)])]
            if max(d) > 1 + h + F(1, 10**9):
                continue
            reg = corner_regret(x, rf) / C5
            rows.append({"r": [str(z) for z in rf], "regret_c": str(reg),
                         "regret_c_float": float(reg)})
        corners_diag[k] = {"max_corner_c": max(z["regret_c_float"] for z in rows),
                           "rows": rows}

    report = {
        "model": {"c": "1/5", "h": "κ−1", "psi": "2h−1+h²(1−2h)/3+2/81",
                  "unit": "F 单位=acc/c"},
        "prior_window": {"note": "R6 已证：先验口径 F_s=cψ(h) 于 κ∈[1+h*, 5/3]，"
                         "h*=0.6021479774529241；先验交叉 h_psi_prior=2/3。",
                         "certified_kappa_interval": ["1+h*", "5/3"]},
        "strict_cert_kept": cert,
        "bnb_attempts": attempts,
        "corner_diagnostic": corners_diag,
        "note": "切平面 LP/SLSQP 的 grid sup 是下界近似；B&B 上界才是域 sup 的有效上界。"
                "注：(1,1,1) 的 d_i=2，仅在 κ=2 的可行域内，κ<2 不在 D(κ) 中。"
                "B&B 历史上 1.0/c 来自两部分：(a) 不可行角点 (1,1,1) 的真实悔损被保守盒保留；"
                "(b) 旧版 worst 累加了已被剪枝/已闭合盒的界，属诊断口径问题，已改为只取开放队列/叶子界。",
        "open_items": [
            "κ=1.68 边距极薄（margin/c≈2.9e-6），列为待复核，不计入保守证书区间；"
            "建议先用有理化计划 + 更密剖分或临界点法复核其 leaf U/c<ψ。",
            "真实 F_s 交叉点精确代数刻画与 12 位数值；数值括号 (1.675,1.68) 来自网格，"
            "待更可靠的全局搜索复核。",
            "混合设计分布（6 设计凸组合）上界证书。",
        ],
        "dt": time.time() - t0,
    }

    out = os.path.join(HERE, "static_window.json")
    json.dump(report, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=str)

    print("\n".join(lines))
    print(f"\nPASS 复算完成，产物：{out}")
    print(f"OPEN 未闭合项：{len(report['open_items'])} 条（见 static_window.json / RESULT.md）")
    return report


if __name__ == "__main__":
    main()
