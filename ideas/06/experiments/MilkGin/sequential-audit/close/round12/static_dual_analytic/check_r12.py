# -*- coding: utf-8 -*-
"""R12 静态对偶一般 κ 证书入口（方向 06）。

用法：
  python check_r12.py            回放 coverage_r12.json / switch_r12.json / relation_r12.json，
                                 逐行 PASS/OPEN，exit 0。
  python check_r12.py --recompute
                                 对闭合段逐中心严格复算（Krawczyk 包含 + 腔室 +
                                 Fraction 区间枚举 + 严格活动集保持），再回放诊断项。

口径：结论性端点 Fraction；float 仅候选根、活动集种子与中心对照。
"""
import os, sys, json, argparse
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R11)


def load(name):
    return json.load(open(os.path.join(HERE, name), encoding="utf-8"))


def group_segments(cov):
    """按档聚合 preservation=True 中心；相邻盒（h±dh）需相交；活动集紧策略数变化即分段。"""
    segs = []
    for regime in ["I", "II"]:
        pts = sorted((F(hk), v, hk) for hk, v in cov[regime].items() if v.get("preservation"))
        cur = []
        for h, v, hk in pts:
            if cur:
                h_prev, v_prev, _ = cur[-1]
                overlap = (h_prev + F(v_prev["dh"])) >= (h - F(v["dh"])) - F(1, 10 ** 12)
                same_set = v_prev["n_tie"] == v["n_tie"]
                if not overlap or not same_set:
                    segs.append((regime, cur)); cur = []
            cur.append((h, v, hk))
        if cur:
            segs.append((regime, cur))
    out = []
    for regime, cur in segs:
        hs = [h for h, _, _ in cur]
        keys = [hk for _, _, hk in cur]
        L0_min = min(F(v["L0"]) for _, v, _ in cur)
        strict = min(F(v["min_slack"]) for _, v, _ in cur)
        center = min(v["center_slack"] for _, v, _ in cur)
        tiers = sorted({v["tier"] for _, v, _ in cur})
        dh = sorted({float(v["dh"]) for _, v, _ in cur})
        n_tie = cur[0][1]["n_tie"]
        out.append(dict(regime=regime, centers=keys,
                        h_lo=str(hs[0]), h_hi=str(hs[-1]),
                        k_lo=str(hs[0] + 1), k_hi=str(hs[-1] + 1),
                        box_lo=str(hs[0] - F(cur[0][1]["dh"])),
                        box_hi=str(hs[-1] + F(cur[-1][1]["dh"])),
                        n=len(hs), L0_min=str(L0_min), regret_lb=str(L0_min / 5),
                        min_center_slack=center, min_strict_slack=str(strict),
                        n_tie=n_tie, tiers=tiers, dh=dh))
    return out


def fmt_seg(s):
    return (f"{s['regime']} 档 κ∈[{s['k_lo']},{s['k_hi']}] h∈[{s['h_lo']},{s['h_hi']}]"
            f"（盒 [{s['box_lo']},{s['box_hi']}]）：{s['n']} 中心，档 {','.join(s['tiers'])}，"
            f"dh={s['dh']}，L0_min={float(F(s['L0_min'])):.5f}（F 单位），"
            f"regret 下界={float(F(s['regret_lb'])):.5f}；最薄中心 slack={s['min_center_slack']:+.6f}，"
            f"最薄严格 slack={float(F(s['min_strict_slack'])):+.6f}，紧策略数={s['n_tie']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()

    cov = load("coverage_r12.json")
    sw = load("switch_r12.json")
    rel = load("relation_r12.json")
    lines = []

    segs = group_segments(cov)

    if args.recompute:
        import cert12
        for s in segs:
            bad = []
            for hk in s["centers"]:
                v = next(v for reg in ("I", "II") for h2, v in cov[reg].items() if h2 == hk)
                res = cert12.verify_center(v["regime"], float(F(hk)), v["tier"])
                if not (res["inclusion"] and res["chamber"] and res["ok"] and res["preservation"]):
                    bad.append(hk)
            if bad:
                lines.append(f"FAIL: 复算 {s['regime']} 段 κ∈[{s['k_lo']},{s['k_hi']}] 未全过：{bad}")
            else:
                lines.append(f"PASS: --recompute {fmt_seg(s)}；逐中心严格复算通过")
    else:
        for s in segs:
            lines.append(f"PASS: {fmt_seg(s)}")

    # 仅 LB（包含+腔室+严格下界通过，中心诊断 slack 为负，活动集保持未闭合）
    lb_only = []
    for regime in ["I", "II"]:
        for hk, v in cov[regime].items():
            if v.get("ok") and not v.get("preservation"):
                lb_only.append((regime, hk, v["center_slack"], v["L0"], v["tier"], v["dh"]))
    for regime, hk, cs, L0, tier, dh in sorted(lb_only, key=lambda x: x[1]):
        lines.append(f"OPEN: h={hk} ({regime}, {tier}, dh={dh}) 仅下界证书："
                     f"L0={float(F(L0)):.5f}，中心 slack={cs:+.5f}（过渡段活动集保持未闭合）")

    # κ_entry
    b = sw["entry_bracket"]
    e = sw["entry"]
    inc_fine = [float(k) for k, v in e.items()
                if v["kkt_fine"]["sign"] == "positive" and v["kkt_fine"]["inclusion"]]
    inc_vf = [float(k) for k, v in e.items()
              if v["kkt_vfine"]["sign"] == "positive" and v["kkt_vfine"]["inclusion"]]
    face = sw.get("face", {})
    face_inc = [k for k, v in face.items() if v.get("inclusion")]
    face_status = ("面支 2×2 Krawczyk 包含成立于 " + ",".join(face_inc) if face_inc
                   else "面支 2×2 Krawczyk 包含未成立（见 switch_r12.json face 段）")
    lines.append(
        f"OPEN: κ_entry(q 0→正) 未严格夹逼：数值括号 ({b['left_last']}, {b['right_first']})；"
        f"细 q 盒 r=0.0001 q.lo>0 且包含自 {min(inc_fine) if inc_fine else '—'} 起，"
        f"极细 r=0.00005 自 {min(inc_vf) if inc_vf else '—'} 起；"
        f"左侧 q=0 边界支：{face_status}；面内驻点唯一性已诊断，"
        f"但 q=0 面全局最优性/分支唯一性未认证，严格区间夹逼未闭合")

    # κ_switch
    sw_rows = sw["switch"]
    mixed = [k for k, v in sw_rows.items() if v["regime"] == "mixed"]
    first_mixed, last_mixed = min(mixed), max(mixed)
    left_I = [k for k, v in sw_rows.items()
              if v["regime"] == "I" and float(k) < float(first_mixed)]
    right_II = [k for k, v in sw_rows.items()
                if v["regime"] == "II" and float(k) > float(last_mixed)]
    wobble = [(k, v["n_active"], v["a11"]) for k, v in sw_rows.items()
              if (v["regime"] != "mixed") and float(first_mixed) < float(k) < float(last_mixed)]
    lines.append(
        f"OPEN: κ_switch(I→II) 未闭合：纯 I 至 {max(left_I)}，混合段 [{first_mixed},{last_mixed}]，"
        f"纯 II 自 {min(right_II)}；数值括号 I→mixed ({max(left_I)},{first_mixed})，"
        f"mixed→II ({last_mixed},{min(right_II)})；混合段内数值摆动 {wobble}；"
        f"活动集 18/9/6 未做严格符号分解")

    # L 与 ψ 关系
    sm = rel["summary"]
    if sm["all_L1_lt_psi"]:
        lines.append(f"PASS: 闭合段 L<ψ 全程成立：L0_min={float(F(sm['L0_min'])):.5f}，"
                     f"L1_max={float(F(sm['L1_max'])):.5f}，"
                     f"最薄 ψ−L0={float(F(sm['min_psi_minus_L0'])):.5f}；无 L≥ψ 区间；"
                     f"L 为合法对偶下界，未追上 ψ")
    else:
        lines.append("OPEN: 闭合段存在 L1≥ψ 中心，需复核")

    for ln in lines:
        print(ln)
    print(f"\n== 合计 {len(lines)} 行 ==")
    return 0


if __name__ == "__main__":
    sys.exit(main())
