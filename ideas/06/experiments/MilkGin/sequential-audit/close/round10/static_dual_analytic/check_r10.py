# -*- coding: utf-8 -*-
"""R10 静态对偶一般 κ 证书入口（方向 06）。

用法：
  python check_r10.py            回放 coverage_r10.json / switch_r10.json / relation_r10.json，
                                 逐行 PASS/OPEN，exit 0。
  python check_r10.py --recompute
                                 对保守闭合段逐中心严格复算（Krawczyk 包含 + 腔室 +
                                 Fraction 区间枚举 + 严格活动集保持），再回放诊断项。

口径：结论性端点 Fraction；float 仅候选根、活动集种子与中心对照。
"""
import os, sys, json, argparse
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9)


def load(name):
    return json.load(open(os.path.join(HERE, name), encoding="utf-8"))


def group_segments(cov):
    """按档聚合连续 preservation=True 中心；校验相邻重叠 ≤ 2dh。"""
    segs = []
    for regime in ["I", "II"]:
        hs = sorted((F(hk), v) for hk, v in cov[regime].items() if v.get("preservation"))
        cur = []
        for h, v in hs:
            if cur and h - cur[-1][0] > F(1, 100) + 1e-12:
                segs.append((regime, cur)); cur = []
            cur.append((h, v))
        if cur:
            segs.append((regime, cur))
    out = []
    for regime, cur in segs:
        hs = [h for h, _ in cur]
        L0_min = min(F(v["L0"]) for _, v in cur)
        slack = min(v["center_slack"] for _, v in cur)
        strict = min(F(v["min_slack"]) for _, v in cur)
        out.append(dict(regime=regime, centers=[str(h) for h in hs],
                        h_lo=str(hs[0]), h_hi=str(hs[-1]),
                        k_lo=str(hs[0] + 1), k_hi=str(hs[-1] + 1),
                        n=len(hs), L0_min=str(L0_min),
                        regret_lb=str(L0_min / 5),
                        min_center_slack=slack, min_strict_slack=str(strict),
                        n_tie=cur[0][1]["n_tie"]))
    return out


def fmt_seg(s):
    return (f"{s['regime']} 档 κ∈[{s['k_lo']},{s['k_hi']}] h∈[{s['h_lo']},{s['h_hi']}]："
            f"{s['n']} 中心，dh=0.005，tier B，L0_min={s['L0_min']}（F 单位），"
            f"regret 下界={s['regret_lb']}；最薄中心 slack={s['min_center_slack']:+.6f}，"
            f"最薄严格 slack={float(F(s['min_strict_slack'])):+.6f}，紧策略数={s['n_tie']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()

    cov = load("coverage_r10.json")
    sw = load("switch_r10.json")
    rel = load("relation_r10.json")
    lines = []

    segs = group_segments(cov)

    if args.recompute:
        import cert10
        for s in segs:
            centers = [float(F(h)) for h in s["centers"]]
            rep = cert10.verify_interval(s["regime"], centers, tier="B")
            if not rep["all_preservation"]:
                lines.append(f"FAIL: 复算 {s['regime']} 段 κ∈[{s['k_lo']},{s['k_hi']}] 未全过")
            else:
                lines.append(f"PASS: --recompute {fmt_seg(s)}；overlap={rep['overlap']}")
    else:
        for s in segs:
            lines.append(f"PASS: {fmt_seg(s)}")

    # 仅 LB（包含+腔室+严格下界通过，中心诊断 slack 为负，活动集保持未闭合）
    lb_only = []
    for regime in ["I", "II"]:
        for hk, v in cov[regime].items():
            if v.get("ok") and not v.get("preservation"):
                lb_only.append((regime, hk, v["center_slack"], v["L0"]))
    for regime, hk, cs, L0 in sorted(lb_only, key=lambda x: x[1]):
        lines.append(f"OPEN: h={hk} ({regime}) 仅下界证书：L0={float(F(L0)):.5f}，"
                     f"中心 slack={cs:+.5f}（过渡段活动集保持未闭合）")

    # κ_entry
    b = sw["entry_bracket"]
    lines.append(f"OPEN: κ_entry(q 0→正) 未严格夹逼：数值括号 ({b['left_last']}, {b['right_first']})；"
                 f"KKT 族根 q 区间符号：≥{b['kkt_pos_first']} 证书 q>0，"
                 f"≤{b['left_last']} 绕 0 跨档，1.696 跨档未决")

    # κ_switch
    sw_rows = sw["switch"]
    pure_I = [k for k, v in sw_rows.items() if v["regime"] == "I"]
    mixed = [k for k, v in sw_rows.items() if v["regime"] == "mixed"]
    pure_II = [k for k, v in sw_rows.items() if v["regime"] == "II"]
    lines.append(f"OPEN: κ_switch(I→II) 未闭合：纯 I 至 {max(pure_I)}，混合段 [{min(mixed)},{max(mixed)}]，"
                 f"纯 II 自 {min(pure_II)}；数值括号 I→mixed ({max(pure_I)},{min(mixed)})，"
                 f"mixed→II ({max(mixed)},{min(pure_II)})；活动集 18/9/12 并列未严格分解")

    # L 与 ψ 关系
    sm = rel["summary"]
    if sm["all_L1_lt_psi"]:
        lines.append(f"PASS: 闭合段 L<ψ 全程成立：L0_min={sm['L0_min']}，L1_max={sm['L1_max']}，"
                     f"最薄 ψ−L0={sm['min_psi_minus_L0']}；无 L≥ψ 区间；L 为合法对偶下界，未追上 ψ")
    else:
        lines.append("OPEN: 闭合段存在 L1≥ψ 中心，需复核")

    for ln in lines:
        print(ln)
    print(f"\n== 合计 {len(lines)} 行 ==")
    return 0


if __name__ == "__main__":
    sys.exit(main())
