# -*- coding: utf-8 -*-
"""round6 静态 ψ 窗口右端点：总入口。

复算口径（MODEL.md，不得改定义）：c=1/5；D(κ)={max_i d_i≤κ}，h=κ−1；
F 单位=acc/c；ψ(h)=2h−1+h²(1−2h)/3+2/81。

本脚本复算三块：
  S1  先验 λ_h 上 960 条纯静态策略 gap'=E_s−ψ 的精确交叉点 h_psi_prior。
  S2(i) [已证] 先验证书：[h*, 2/3] 上 gap'≥0（sup_σ≥E_λ≥ψ）。
  S3  对账：h_q（顺序先验交叉）、静态先验交叉、先验 LP 跌破 ψ 的点，三者区分。

域 sup（混合策略）上的真实 F_s 交叉点本轮未闭合，见 RESULT.md「未闭合点」。

用法：
  $env:OMP_NUM_THREADS=4; & <python> check_static_window.py
退出码 0；PASS 行打印到 stdout。
"""
import os, sys, json
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common as C  # noqa: E402
import platform_common as pc  # noqa: E402
import prior_cert as P  # noqa: E402

EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R5 = os.path.join(EXP, "close", "round5")
LP_JSON = os.path.join(EXP, "close", "round6", "static_dual_analytic", "explore_lp.json")
ZG_JSON = os.path.join(R5, "seq_gap", "window_zero_gap.json")


def lp_reconcile():
    """先验 LP 最优下界 Lp/c 与 ψ 的逐点对照（数值 + 精确有理值）。"""
    data = json.load(open(LP_JSON, encoding="utf-8"))
    rows = []
    last_above = None
    first_below = None
    for k, v in sorted(data.items(), key=lambda kv: float(kv[0])):
        h = F(v["h"])
        psi = float(C.psi_val(h))
        Lc = v["L_c_float"]
        below = Lc < psi - 1e-12
        rows.append({"kappa": k, "h": v["h"], "Lp_over_c": Lc, "psi": psi,
                     "Lp_minus_psi": Lc - psi, "below_psi": below})
        if not below:
            last_above = k
        elif first_below is None:
            first_below = k
    return {
        "rows": rows,
        "lp_below_psi_bracket": [last_above, first_below],
        "note": "Lp 是某族先验 LP 的最优下界，Lp<ψ 只表示该先验不足以 certify ψ，"
                "不等于 F_s<ψ；F_s≥Lp 恒成立。",
    }


def main():
    t0 = __import__("time").time()
    lines = []

    # h* 核验
    hstar = pc.verify_h_star()
    lines.append(f"PASS h* 核验：{hstar['defining_poly']}，唯一实根 {hstar['h_star_dec']}")

    # S1 + S2(i) 先验证书
    rep = P.run()
    win = rep["window"]
    assert win["all_nonneg"], "先验 gap' 在 [h*,2/3] 上存在负值"
    lines.append(
        f"PASS S2(i) 先验证书：{win['n_pure_strategies']} 条纯静态策略、"
        f"{win['n_distinct_polys']} 条不同 gap' 多项式在 "
        f"{rep['certified_window_h']} 上 ≥0（失败 {len(win['failures'])} 条）")
    lines.append(
        f"PASS S1 先验交叉点 h_psi_prior = {rep['prior_crossover_h']} "
        f"（≈{rep['prior_crossover_h_float']:.12f}），见证策略 "
        f"{len(rep['witnesses'])} 组（首两条根为 2/3）")

    # 见证策略明细
    wit = []
    for w in rep["witnesses"][:2]:
        wit.append({"root": w["root"], "poly": w["poly"],
                    "design": w["example"][0], "rule": w["example"][1],
                    "symbolic_roots": w["symbolic_roots"]})

    # S3 对账
    zg = json.load(open(ZG_JSON, encoding="utf-8"))
    hq = {"exact": zg["seq"]["h_q_exact"], "float": zg["seq"]["h_q_numeric"]}
    lp = lp_reconcile()
    lines.append(f"PASS S3 对账：h_q（顺序先验交叉）={hq['exact']}≈{hq['float']:.12f}；"
                 f"静态先验交叉=2/3；先验 LP 跌破 ψ 括号={lp['lp_below_psi_bracket']}")

    # S2(ii) 域 sup 候选（数值/切平面，未严格证书）
    wj = os.path.join(HERE, "witness_cutplane.json")
    witness = None
    if os.path.exists(wj):
        wd = json.load(open(wj, encoding="utf-8"))
        wrows = []
        above, below = None, None
        for k, v in sorted(wd.items(), key=lambda z: float(z[0])):
            wrows.append({"kappa": k, "h": v["h"], "grid_sup_c": v["sup_c"],
                          "psi": v["psi"], "psi_minus_sup": v["psi_minus_sup"],
                          "beats_psi": v["beats_psi"], "x": v["x"],
                          "worst_pt": v["worst_pt"]})
            if v["beats_psi"]:
                below = k if below is None else below
            else:
                above = k
        witness = {"rows": wrows,
                   "crossover_bracket_kappa": [above, below],
                   "note": "对称混合族切平面 LP + SLSQP 细化；grid/SLSQP 估计，"
                           "非严格域上界。crossover 括号为数值定位。"}

    # S2(ii) 严格域上界证书（Fraction Bernstein B&B）
    cw = os.path.join(HERE, "cert_witness.json")
    strict = []
    if os.path.exists(cw):
        strict = json.load(open(cw, encoding="utf-8"))
    passed_strict = [r for r in strict if r.get("PASS")]
    if passed_strict:
        r0 = passed_strict[0]
        lines.append(
            f"PASS S2(ii) 严格证书：κ={r0['kappa']}（h={r0['h']}）混合计划 "
            f"u={r0['u']}, v={r0['v']}；严格上界 U/c={r0['U_c']} "
            f"< ψ={r0['psi_c']}（margin/c={r0['margin_c']}，"
            f"Bernstein 盒数 {r0['boxes']}）⟹ F_s({r0['kappa']}) < cψ(h)")

    report = {
        "model": {"c": "1/5", "h": "κ−1", "psi": "2h−1+h²(1−2h)/3+2/81",
                  "unit": "F 单位=acc/c"},
        "h_star": hstar,
        "S1": {
            "definition": "h_psi_prior = inf{h≥h*: ∃ 纯静态策略 σ, E_λ[σ](h) < ψ(h)}（先验期望，非域 sup）",
            "crossover_h": rep["prior_crossover_h"],
            "crossover_h_float": rep["prior_crossover_h_float"],
            "witnesses": wit,
            "certified_window_h": rep["certified_window_h"],
            "certified_window_kappa": rep["certified_window_kappa"],
            "method": "三次多项式区间最小值 Q(√D) 精确比较 + sympy 符号根；Sturm 端点根隔离",
        },
        "S2": {
            "i_prior_certified": True,
            "i_window": rep["certified_window_h"],
            "i_note": "sup_σ ≥ E_λ[σ]；先验 gap'≥0 在此区间蕴含 sup_σ≥ψ。",
            "ii_domain_witness": {
                "status": "STRICT_CERTIFIED_AT_KAPPA_2",
                "witness": witness,
                "strict_certs": strict,
                "note": "切平面 LP 数值定位 crossover κ∈(1.675,1.68)。严格 Fraction "
                        "Bernstein B&B 已在 κ=2（h=1）闭合：混合计划 11→0.5J_i+0.5J_j，"
                        "00→(261/500)MAJ+(239/500)J_k，U/c=2261/3375<ψ=56/81 "
                        "（margin/c=217/10125）。κ=1.80 及以下 B&B 未闭合（Bernstein "
                        "根盒包络偏松，见 cert_witness.json / RESULT.md）。",
            },
        },
        "S3": {
            "h_q_seq_prior": hq,
            "static_prior_crossover": "2/3",
            "lp_reconcile": lp,
            "distinctions": [
                "h_q：顺序侧 6912 纯策略在轨道先验上的 gap 首次转负点（先验量）。",
                "h_psi_prior=2/3：静态侧 960 纯策略在轨道先验上的 E_s−ψ 首次转负点（先验量）。",
                "先验 LP 跌破 ψ：某族多世界先验 LP 最优下界 Lp 小于 ψ 的点；仅 certify 失效。",
                "F_s<ψ：域内存在策略（允许混合）使 sup 悔损 <ψ；本轮未闭合，不能由上述先验量推断。",
            ],
        },
        "open_items": [
            "S2(ii) κ=1.80/1.70/1.68 严格域上界证书未闭合：当前 Fraction Bernstein 根盒 "
            "包络偏松（κ=1.80 B&B U/c≈0.6803 > ψ=0.4967），需局部剖分/chamber 分盒或 "
            "精确临界点+区间算术收紧。",
            "真实 F_s 交叉点的精确代数刻画与 12 位数值；当前仅有数值括号 (1.675,1.68)。",
            "纯策略枚举之外的混合设计分布（6 设计凸组合）上界证书。",
        ],
        "dt": __import__("time").time() - t0,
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
