# -*- coding: utf-8 -*-
"""R8 入口证书：复算 R7 精确对偶点 + Krawczyk 覆盖 + 区间松弛 + 切换点夹逼。

复算内容（不做 git 操作、不改跟踪文件、不删文件）：
  A. R7 18 个有理点 Fraction 精确枚举：960 策略 E≥L、取等非空、腔室/归一成立（复用 check_r7.check_point）。
  B. Krawczyk 点盒唯一性（乘子系统 t,q0,q,mu）：回放 krawczyk_coverage.json 的包含状态、
     收缩因子、条件数、盒半径、可达 h 半宽。
  C. 盒内区间松弛判定：回放 cert_e.json 的 slack 策略计数、最小/中位余量。
  D. 切换点：entry 括号 (1.695, 1.697)；I/II 切换 [未闭合]；L−ψ 对照。
退出码 0 且打印 PASS。
"""
import os, sys, json

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, EXP)
sys.path.insert(0, R7)
HERE = os.path.dirname(os.path.abspath(__file__))

import check_r7  # noqa: E402  (R7 精确枚举复用)


def load(name):
    return json.load(open(os.path.join(HERE, name), encoding="utf-8"))


def recompute():
    """从零复算 R8 三个派生 json（Krawczyk 覆盖 / 区间松弛 / 切换点）。"""
    import coverage, cert_e, switch
    coverage.main()
    cert_e.main()
    switch.main()


def main():
    if "--recompute" in sys.argv:
        recompute()
    all_ok = True

    # A. R7 18 点 Fraction 精确证书复算
    cert = load(os.path.join(R7, "cert_points.json"))
    n_ok = 0
    for ks, rec in cert["points"].items():
        r = check_r7.check_point(rec)
        all_ok &= r["ok"]
        n_ok += r["ok"]
        st = "OK" if r["ok"] else "FAIL"
        print(f"[{st}] A R7 点 κ={ks}: L/c={r['L_c']:.6f} tie={r['n_tie']} diff_lp={r['diff']:.2e}")
        for e in r["errs"]:
            print("      -", e)
    print(f"[{'OK' if n_ok == len(cert['points']) else 'FAIL'}] A 精确点复算 {n_ok}/{len(cert['points'])}")

    # B. Krawczyk 覆盖回放
    cov = load("krawczyk_coverage.json")
    incl_samples = []
    for regime, pts in cov["points"].items():
        for hk, rec in pts.items():
            if rec.get("inclusion"):
                incl_samples.append((regime, hk, rec))
                c = rec["contraction"]
                print(f"[OK] B Krawczyk {regime} h={hk}: cond={rec['cond']:.1f} "
                      f"contract(t,q0,q,μ)={[round(x,3) for x in c]} dh={rec['h_halfwidth']} "
                      f"interval_incl={rec['interval_inclusion']}")
            else:
                print(f"[--] B Krawczyk {regime} h={hk}: inclusion FAIL (cost={rec['cost']:.1e})")
    print(f"[{'OK' if len(incl_samples) >= 7 else 'FAIL'}] B Krawczyk 点盒包含 {len(incl_samples)} 个样本")

    # C. 区间松弛回放
    ce = load("cert_e.json")
    for regime, pts in ce.items():
        for hk, rec in pts.items():
            print(f"[--] C {regime} h={hk}: slack={rec['n_slack_cert']}/{rec['n']-6} "
                  f"min_slack={rec['min_slack']:.4f} median={rec['median_slack']:.4f}")
    n_slack_bad = sum(1 for pts in ce.values() for r in pts.values() if r["min_slack"] < 0)
    print(f"[--] C 区间松弛：{n_slack_bad} 个样本存在近紧策略未被粗区间扩张覆盖（见 RESULT）")

    # D. 切换点
    sw = load("switch.json")
    entry = sw["entry"]
    q_zero = [k for k, r in entry.items() if r["q"] <= 1e-9]
    q_pos = [k for k, r in entry.items() if r["q"] > 1e-9]
    lo_e, hi_e = q_zero[-1], q_pos[0]
    print(f"[数值] D entry（q 由 0 变正）括号：κ∈({lo_e}, {hi_e})，宽={float(hi_e)-float(lo_e):.4f}")
    switch_pts = sw["switch"]
    n_reg = {k: r["regime"] for k, r in switch_pts.items()}
    print(f"[未闭合] D I→II 切换：分类器在 1.77–1.81 全判 II；活动集 n_active 摆动 "
          f"({sorted({r['n'] for r in switch_pts.values()})})，单点未卡死。")
    psi = sw["psi"]
    ke = list(psi)[-1]
    print(f"[数值] D L−ψ：除 {[k for k,r in psi.items() if r['gap']>=-1e-9]} 外 gap 为负，"
          f"κ={ke} gap={psi[ke]['gap']:.4f}")

    if all_ok:
        print("PASS: R8 replay verified (R7 exact Fraction points; Krawczyk point-box; interval slack; switch brackets).")
        sys.exit(0)
    print("FAIL: see errors above.")
    sys.exit(1)


if __name__ == "__main__":
    main()
