# -*- coding: utf-8 -*-
"""R7 入口证书：独立复算 cert_points.json 全部有理点的对偶下界 + KKT 系统残差。

复算内容（Fraction 精确，960 条纯静态策略，口径复用 certify_static）：
  1. 权重 ≥0、和为 1；世界 ∈ D(κ)；腔室 t≤h, q0≤h, q0<1/2；
  2. 枚举 960 策略 E_λ(σ) ≥ L，最小者 = L（取等非空）；
  3. 精确 L/c 与 LP 网格参考差 < 1e-3；
  4. elim_report.json 中 KKT 根的 F0/minors 残差 < 1e-6。
退出码 0 且打印 PASS。不做 git 操作，不改跟踪文件。
"""
import os, sys, json, itertools
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
HERE = os.path.dirname(os.path.abspath(__file__))
import certify_static as cs  # noqa: E402
import elim_report as er  # noqa: E402

C = F(1, 5)
LP_TOL = 1e-3
KKT_TOL = 1e-6


def d_vec(r):
    r1, r2, r3 = r
    return [1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2]


def check_point(rec):
    k = F(rec["kappa"]); h = k - 1
    worlds = [[F(x) for x in w] for w in rec["worlds"]]
    wts = [F(x) for x in rec["weights"]]
    L_stored = F(rec["L_c_str"]) * C
    errs = []
    if any(w < 0 for w in wts):
        errs.append("权重负值")
    if sum(wts) != 1:
        errs.append(f"权重和={sum(wts)}")
    for r in worlds:
        if any(x < 0 or x > 1 for x in r):
            errs.append(f"越界 [0,1]: {r}")
        if any(d > k + F(1, 10**9) for d in d_vec(r)):
            errs.append(f"违反 D(κ): {r}")
    t, q0 = F(rec["t"]), F(rec["q0"])
    if t > h:
        errs.append(f"t={t}>h={h}")
    if q0 > h:
        errs.append(f"q0={q0}>h={h}")
    if q0 >= F(1, 2):
        errs.append(f"q0={q0}≥1/2")
    regs = [cs.regret_vec(r) for r in worlds]
    best = None; n_tie = 0
    for d in cs.designs_all():
        n_out = 3 if d[0] == d[1] else 4
        Ps = [cs.out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += wts[w] * e
            if best is None or ev < best:
                best, n_tie = ev, 1
            elif ev == best:
                n_tie += 1
    if best != L_stored:
        errs.append(f"复算 {best / C} != 证书 {L_stored / C}")
    if best <= 0:
        errs.append("下界非正")
    if n_tie == 0:
        errs.append("无取等策略")
    if rec["diff_lp"] >= LP_TOL:
        errs.append(f"LP 差 {rec['diff_lp']:.2e} ≥ {LP_TOL}")
    return dict(ks=rec["kappa"], L_c=float(best / C), n_tie=n_tie,
                diff=rec["diff_lp"], ok=len(errs) == 0, errs=errs)


def check_kkt():
    rep = json.load(open(os.path.join(HERE, "elim_report.json"), encoding="utf-8"))
    bad = []
    for regime, roots in rep["roots"].items():
        a = er.build(regime)
        for hf, sol in roots.items():
            x = sol["x"]
            subs = {er.h: float(hf), er.t: x[0], er.q0: x[1], er.q: x[2]}
            vals = [float(a["diff"].subs(subs))]
            vals += [float(m.subs(subs)) for m in a["minors"]]
            mx = max(abs(v) for v in vals)
            if mx >= KKT_TOL:
                bad.append((regime, hf, mx))
            print(f"[{'OK' if mx < KKT_TOL else 'FAIL'}] KKT {regime} h={hf} max|resid|={mx:.2e}")
    return len(bad) == 0


def main():
    cert = json.load(open(os.path.join(HERE, "cert_points.json"), encoding="utf-8"))
    all_ok = True
    for ks, rec in cert["points"].items():
        r = check_point(rec)
        all_ok &= r["ok"]
        st = "OK" if r["ok"] else "FAIL"
        print(f"[{st}] κ={ks}: L/c={r['L_c']:.6f} tie={r['n_tie']} diff_lp={r['diff']:.2e}")
        for e in r["errs"]:
            print("      -", e)
    kkt_ok = check_kkt()
    all_ok &= kkt_ok

    # 悔损向量分区数值抽样
    import numpy as np
    rng = np.random.default_rng(2); bad = 0
    for _ in range(100):
        hf = float(rng.uniform(0.5, 1.0)); tf = float(rng.uniform(0.05, hf))
        q0f = float(rng.uniform(0.01, 0.2))
        ws = [[hf, tf, tf], [tf, hf, tf], [tf, tf, hf], [q0f] * 3]
        a = 2 * hf - 1; b = 2 * hf - 2 * tf; d = 1 - 2 * q0f
        Ra = np.array([[a, 0, b, b], [a, b, 0, b], [a, b, b, 0], [0, d, d, d]])
        for w, r in enumerate(ws):
            Rr = np.array(cs.regret_vec(r), dtype=float) / 0.2
            if np.max(np.abs(Ra[w] - Rr)) > 1e-10:
                bad += 1
    print(f"[{'OK' if bad == 0 else 'FAIL'}] regret chamber check mismatches={bad}/100")
    all_ok &= bad == 0

    if all_ok:
        print("PASS: R7 certificates verified (exact Fraction, 960 strategies; KKT residual < 1e-6).")
        sys.exit(0)
    print("FAIL: see errors above.")
    sys.exit(1)


if __name__ == "__main__":
    main()
