# -*- coding: utf-8 -*-
"""R6 入口证书：独立复算 dual_analytic.json 中每个有理 κ 点的静态对偶下界。

复算内容（Fraction 精确，复用 certify_static 的枚举口径，960 条纯静态策略）：
  1. 权重非负、和为 1；
  2. 全部支撑世界 ∈ D(κ)：r∈[0,1]，d_i=1−r_i+r_j+r_l ≤ κ；
  3. 腔室条件：t≤h，q0≤h，q0<1/2（轨道高峰=J_i、对角=MAJ 的最优动作分区成立）；
  4. 枚举全部 6 设计 × 确定性规则，E_λ(σ) ≥ L（F 单位），且存在策略取等（互补松弛）；
  5. 精确 L/c 与连续 LP 参考值差 < 1e-3（结构一致性，非最优性证明）。

退出码 0 且打印 PASS 行。不做 git 操作，不改已跟踪文件。
"""
import os, sys, json, itertools
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
sys.path.insert(0, os.path.join(EXP, "static"))
import certify_static as cs  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
C = F(1, 5)

# R5 / 本轮 LP 参考值（L/c，float），仅用于 1e-3 结构一致性对照
LP_REF = {
    "1.65": 0.282441, "1.68": 0.327838, "1.7": 0.347815, "1.72": 0.364343,
    "1.75": 0.388089, "1.78": 0.409497, "1.8": 0.419688, "1.85": 0.439576,
    "1.9": 0.455574, "2": 0.478711,
}


def d_vec(r):
    r1, r2, r3 = r
    return [1 - r1 + r2 + r3, 1 - r2 + r1 + r3, 1 - r3 + r1 + r2]


def check_point(ks, rec):
    k = F(rec["kappa"])
    h = k - 1
    worlds = [[F(x) for x in w] for w in rec["worlds"]]
    wts = [F(x) for x in rec["weights"]]
    L_stored = F(rec["L_c_str"]) * C  # 转回 acc 单位

    errs = []
    # 1. 权重
    if any(w < 0 for w in wts):
        errs.append("权重存在负值")
    if sum(wts) != 1:
        errs.append(f"权重和={sum(wts)} != 1")
    # 2. 可行域
    for r in worlds:
        if any(x < 0 or x > 1 for x in r):
            errs.append(f"世界越界 [0,1]: {r}")
        if any(d > k + F(1, 10**9) for d in d_vec(r)):
            errs.append(f"世界违反 D(κ): {r} d={d_vec(r)}")
    # 3. 腔室
    t = F(rec["t"]); q0 = F(rec["q0"])
    if t > h:
        errs.append(f"t={t} > h={h}")
    if q0 > h:
        errs.append(f"q0={q0} > h={h}")
    if q0 >= F(1, 2):
        errs.append(f"q0={q0} ≥ 1/2，对角最优动作分区失效")
    # 4. 全策略枚举：E ≥ L，记录取等策略
    regs = [cs.regret_vec(r) for r in worlds]
    best = None
    n_tie = 0
    for d in cs.designs_all():
        n_out = 3 if d[0] == d[1] else 4
        Ps = [cs.out_probs(r, d) for r in worlds]
        for rule in itertools.product(range(4), repeat=n_out):
            ev = F(0)
            for w, r in enumerate(worlds):
                e = sum(Ps[w][o] * regs[w][rule[o]] for o in range(n_out))
                ev += wts[w] * e
            if best is None or ev < best:
                best = ev; n_tie = 1
            elif ev == best:
                n_tie += 1
    if best != L_stored:
        errs.append(f"精确下界复算 {best / C} != 证书 {L_stored / C}")
    if best <= 0:
        errs.append("下界非正")
    if n_tie == 0:
        errs.append("无策略取等（互补松弛失败）")
    # 5. LP 参考对照
    ref = LP_REF.get(ks)
    diff = abs(float(best / C) - ref) if ref is not None else None
    if diff is not None and diff >= 1e-3:
        errs.append(f"与 LP 参考差 {diff:.2e} ≥ 1e-3")

    return dict(ks=ks, L_c=float(best / C), n_tie=n_tie,
                ref=ref, diff=None if diff is None else float(diff),
                ok=len(errs) == 0, errs=errs)


def main():
    cert = json.load(open(os.path.join(HERE, "dual_analytic.json"), encoding="utf-8"))
    rows = []
    all_ok = True
    for ks, rec in cert["points"].items():
        r = check_point(ks, rec)
        rows.append(r)
        all_ok &= r["ok"]
        status = "OK" if r["ok"] else "FAIL"
        ref = "" if r["ref"] is None else f" ref={r['ref']:.6f} diff={r['diff']:.2e}"
        print(f"[{status}] κ={ks}: L/c={r['L_c']:.6f} tie={r['n_tie']}{ref}")
        for e in r["errs"]:
            print(f"      - {e}")

    # 悔损向量分区一致性（数值抽样，解析向量 vs certify_static）
    import numpy as np
    rng = np.random.default_rng(1)
    bad = 0
    for _ in range(100):
        hf = float(rng.uniform(0.5, 1.0)); tf = float(rng.uniform(0.05, hf))
        q0f = float(rng.uniform(0.01, 0.2))
        ws = [[hf, tf, tf], [tf, hf, tf], [tf, tf, hf], [q0f] * 3]
        a = 2 * hf - 1; b = 2 * hf - 2 * tf; d = 1 - 2 * q0f
        Ranal = np.array([[a, 0, b, b], [a, b, 0, b], [a, b, b, 0], [0, d, d, d]])
        for w, r in enumerate(ws):
            Rreal = np.array(cs.regret_vec(r), dtype=float) / 0.2
            if np.max(np.abs(Ranal[w] - Rreal)) > 1e-10:
                bad += 1
    print(f"[{'OK' if bad == 0 else 'FAIL'}] regret-vector chamber check: mismatches={bad}/100")
    all_ok &= bad == 0

    if all_ok:
        print("PASS: all dual lower-bound certificates verified (exact Fraction, 960 strategies).")
        sys.exit(0)
    print("FAIL: see errors above.")
    sys.exit(1)


if __name__ == "__main__":
    main()
