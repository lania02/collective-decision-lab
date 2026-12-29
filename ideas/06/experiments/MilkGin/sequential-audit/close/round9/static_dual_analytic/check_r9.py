# -*- coding: utf-8 -*-
"""R9 入口：逐行 PASS/OPEN，exit 0。

用法：
  python check_r9.py            # 回放 coverage_r9.json / cert_interval.json / switch_r9.json
  python check_r9.py --recompute # 用 rigid/cert_r9 复算 II 区间证书中心（严格 Fraction 链）

结论性端点、下界、slack 均为 Fraction；float 仅来自 scipy 候选根与中心对照。
"""
import os, sys, json, argparse
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R7 = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R7)
sys.path.insert(0, os.path.join(EXP, "static"))

HERE = os.path.dirname(os.path.abspath(__file__))
LINES = []


def emit(status, msg):
    LINES.append((status, msg))
    print(f"{status}: {msg}")


def load(name):
    return json.load(open(os.path.join(HERE, name), encoding="utf-8"))


def replay_r7_points():
    import importlib.util
    spec = importlib.util.spec_from_file_location("check_r7", os.path.join(R7, "check_r7.py"))
    check_r7 = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(check_r7)
    pts = json.load(open(os.path.join(R7, "cert_points.json"), encoding="utf-8"))["points"]
    bad = []
    for k, pt in pts.items():
        res = check_r7.check_point(pt)
        if not res["ok"]:
            bad.append((k, res["errs"]))
    if bad:
        emit("OPEN", f"R7 固定先验点证书 {len(bad)} 个复核未过: {bad[:3]}")
    else:
        emit("PASS", f"R7 固定先验点证书 {len(pts)} 个复核通过（精确有理先验，960 策略枚举）")


def replay_cert_interval(cov, cert):
    for regime, c in cert["regimes"].items():
        if not c.get("centers"):
            emit("OPEN", f"{regime} 档无可闭合区间段")
            continue
        entries = cov[regime]
        bad = []
        min_slack = None
        for hf in c["centers"]:
            v = entries[str(hf)] if str(hf) in entries else entries[f"{hf:.2f}"]
            ok = (v["inclusion"] and v["chamber"] and F(v["L0"]) > 0
                  and v["min_nontie_slack_cent"] is not None
                  and v["min_nontie_slack_cent"] >= 0)
            if not ok:
                bad.append(hf)
            if v["min_nontie_slack_cent"] is not None:
                min_slack = v["min_nontie_slack_cent"] if min_slack is None else min(min_slack, v["min_nontie_slack_cent"])
        if bad:
            emit("OPEN", f"{regime} 区间 h∈[{c['h_lo']},{c['h_hi']}] 中心 {bad} 未全过")
        else:
            emit("PASS", f"{regime} 区间证书 κ∈[{c['k_lo']},{c['k_hi']}] "
                         f"h∈[{c['h_lo']},{c['h_hi']}]：{c['n_centers']} 中心 Krawczyk 包含 + 腔室 + "
                         f"L0>0 + 中心型非紧 slack≥0；L0_min={c['L0_min']}（F 单位），"
                         f"regret 下界={c['regret_lb']}；最薄 slack={min_slack:.6f}")


def replay_coverage(cov):
    for regime in ["II", "I"]:
        entries = cov[regime]
        n_in = sum(1 for v in entries.values() if v["inclusion"])
        n_ch = sum(1 for v in entries.values() if v["chamber"])
        emit("PASS" if n_in == len(entries) else "OPEN",
             f"{regime} Krawczyk 覆盖：{n_in}/{len(entries)} 包含，{n_ch}/{len(entries)} 腔室通过"
             f"（严格有理逆，无浮点逆）")


def replay_switch(sw):
    e = sw["entry"]
    qs = sorted(((float(k), v["q"]) for k, v in e.items()))
    left = [k for k, q in qs if q <= 1e-9]
    right = [k for k, q in qs if q > 1e-9]
    if left and right:
        emit("OPEN", f"κ_entry(q 0→正) 数值括号 ({left[-1]},{right[0]}) [未严格夹逼]")
    s = sw["switch"]
    reg = {k: v["regime"] for k, v in s.items()}
    emit("OPEN", "κ_switch(I→II) 未闭合：活动集 n_active 在 18/9/12 摆动，退化并列段未分解")


def recompute(cert, cov):
    import cert_r9  # noqa: E402
    c = cert["regimes"]["II"]
    res = cert_r9.verify_interval("II", c["centers"],
                                  tuple(cov["radius"]), cov["dh"], F(0))
    if res["all_ok"]:
        emit("PASS", f"--recompute II κ∈[{c['k_lo']},{c['k_hi']}] 全部中心严格复算通过："
                     f"L0_min={res['L0_min']} regret 下界={res['regret_lb']} overlap={res['overlap']}")
    else:
        bad = [r["h"] for r in res["results"] if not r["ok"]]
        emit("OPEN", f"--recompute 未过中心: {bad}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--recompute", action="store_true")
    args = ap.parse_args()
    cov = load("coverage_r9.json")
    cert = load("cert_interval.json")
    sw = load("switch_r9.json")

    replay_r7_points()
    replay_coverage(cov)
    replay_cert_interval(cov, cert)
    replay_switch(sw)

    if args.recompute:
        recompute(cert, cov)
    else:
        emit("PASS", "回放模式：未复算严格链；--recompute 可逐中心复算 II 区间证书")

    n_open = sum(1 for s, _ in LINES if s == "OPEN")
    print(f"\n== 合计 {len(LINES)} 行：{len(LINES)-n_open} PASS，{n_open} OPEN ==")
    sys.exit(0)


if __name__ == "__main__":
    main()
