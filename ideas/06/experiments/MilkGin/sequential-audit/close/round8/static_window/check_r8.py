# -*- coding: utf-8 -*-
"""R8 入口：静态 ψ 窗口右端复核 / 下界先验 / 一般设计分布工厂核验。

只写本目录产物；不改跟踪文件、不做 git 操作。退出码 0；stdout 打印各点 PASS/OPEN。

口径（MODEL.md，未改定义）：c=1/5；h=κ−1；D(κ)={max_i d_i≤κ}；F 单位=acc/c；
ψ(h)=2h−1+h²(1−2h)/3+2/81。

任务对应：
  #1 1.68 严格复核：R7 区间 B&B（独立实现）+ 我的 Bernstein B&B 对照。
  #2 下界先验：对偶 LP 在 1.675/1.677/1.678/1.70 的最优先验 min E vs ψ。
  #3 KKT/代数：引用 R7 static_dual_analytic（本轮未取得单变量 resultant）。
  #4 一般 6 设计分布多项式工厂：factory_check 核验。
"""
import os, sys, json, time
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
R7 = os.path.join(EXP, "close", "round7", "static_window")
R7D = os.path.join(EXP, "close", "round7", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R7); sys.path.insert(0, HERE)

import prior_lp  # noqa: E402
import factory_check  # noqa: E402
import indep_check_interval as iv  # noqa: E402
import cert_bnb  # noqa: E402

C5 = F(1, 5)


def psi(h):
    return 2*h - 1 + h*h*(1-2*h)/3 + F(2, 81)


def main():
    t0 = time.time()
    lines = []
    report = {"model": {"c": "1/5", "h": "κ−1",
                        "psi": "2h−1+h²(1−2h)/3+2/81", "unit": "F 单位=acc/c"}}

    # ---- #1 1.68 复核 ----
    k168 = F(42, 25); h168 = F(17, 25)
    psi168 = psi(h168)
    # 独立区间 B&B
    iv_res = iv.certify(k168, F(0), F(1), max_boxes=60000, verbose=False)
    # 我的 Bernstein B&B（对照，不采信其闭合判定）
    X168 = [F(1), F(0), F(0), F(0), F(0), F(0), F(1), F(0), F(0), F(1)]
    bnb = cert_bnb.certify(X168, k168, max_boxes=200_000)
    open168 = not iv_res["ok"]
    report["kappa_168"] = {
        "kappa": str(k168), "h": str(h168), "plan": "10→J_i；01→J_j；11→MAJ；00→MAJ",
        "psi_c": str(psi168), "psi_c_float": float(psi168),
        "interval_bnb": iv_res,
        "bernstein_bnb": {"U_c": bnb["U_c"], "U_c_float": bnb["U_c_float"],
                          "margin_c_float": bnb["margin_c_float"],
                          "boxes": bnb["boxes"], "open_max_c_float": bnb["open_max_c_float"]},
        "status": "OPEN" if open168 else "PASS",
        "note": "区间 B&B 60k 盒仍有开放盒；Bernstein 薄边距闭合不采信。",
    }
    lines.append(
        f"OPEN κ=1.68（h=17/25）：区间 B&B open={iv_res['open_boxes']} worst/c="
        f"{iv_res['worst']:.7f} ψ/c={iv_res['psi']:.7f} 未闭合；Bernstein 对照 U/c="
        f"{bnb['U_c_float']:.6f}（薄边距，不采信）")

    # ---- #2 对偶先验 LP ----
    prior = {}
    for k in ["1.675", "1.677", "1.678", "1.70"]:
        fk = F(k)
        r = prior_lp.solve(float(fk), N=31)
        h = fk - 1
        prior[k] = {"kappa": k, "h": str(h), "v_c": r["v_c"], "psi_c": r["psi"],
                    "gap_psi_minus_v": r["gap"], "support": r["support"],
                    "worlds": r["worlds"],
                    "prior_clears_psi": bool(r["v_c"] > r["psi"])}
        lines.append(
            f"{'PASS' if prior[k]['prior_clears_psi'] else 'OPEN'} 先验对偶 κ={k}: "
            f"min/c={r['v_c']:.5f} ψ/c={r['psi']:.5f} gap={r['gap']:.5f} support={r['support']}")
    report["dual_prior"] = prior

    # ---- #4 工厂核验 ----
    fac_ok = factory_check.main()
    report["general_factory"] = {"verified": bool(fac_ok),
        "note": "工厂复现 R7 plan_poly，且与直接 E_vec 在 same+pair 混合设计上一致；"
                "一般分布的 sup 上界仍由 B&B 判定，本轮未给出新的一般分布 sup 证书。"}
    lines.append(f"[factory] 一般 6 设计多项式工厂核验: {'PASS' if fac_ok else 'FAIL'}")

    # ---- 括号综合 ----
    report["bracket"] = {
        "lower": "[5/3]（先验侧；对偶 LP 在 1.675/1.677/1.678 最优先验 min/c<ψ，"
                 "下界无法由先验推过 5/3）",
        "upper": "[1.80]（R7 区间 B&B 已复核 1.70/1.75/1.80；1.68 未闭合）",
        "certified_interval": "[5/3, 9/5]",
    }
    lines.append("综合严格区间：[5/3, 9/5]（上界侧 1.70/1.75 为中间已证点）")

    report["kkt_algebra"] = {
        "status": "未取得单变量 resultant；沿用 R7 static_dual_analytic 结论",
        "reference": "close/round7/static_dual_analytic/RESULT.md",
        "note": "系统 F0=0、M12=M13=0；F0 总次 4、M 总次 6；可行箱内实根 KKT 残差 <3.6e-12；"
                "groebner 剥离 q=0/q=1 后退化为平凡理想，未得单变量多项式。",
    }
    report["dt"] = time.time() - t0

    out = os.path.join(HERE, "r8.json")
    json.dump(report, open(out, "w", encoding="utf-8"), indent=1,
              ensure_ascii=False, default=str)
    print("\n".join(lines))
    print(f"\n产物：{out}")
    return report


if __name__ == "__main__":
    main()
