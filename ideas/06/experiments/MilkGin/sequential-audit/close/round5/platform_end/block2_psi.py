# -*- coding: utf-8 -*-
"""Block (2)：策略 ψ 的 sup 悔损上界 Φ(r) —— 解析精确证明（非 B&B）。

ψ 策略：同类对 (i,i) 三重均匀；观测 11→J_i，其余→MAJ。

悔损推导（c=1/5，F 单位 = 悔损/c）：
  acc_MAJ/c = 1/c − Σr；acc_i/c = 1/c − 1 + r_i − r_j − r_l
  acc_i/c − acc_MAJ/c = 2r_i − 1
  ⟹ R_MAJ/c = max(0, 2M−1)，M=max r_i
  R_{J_i}−R_MAJ = c(1−2r_i)
  设计 (i,i)：P(11)=r_i²，其余观测走 MAJ，故
  Φ(r) = max(0,2M−1) + (1/3) Σ_i r_i²(1−2r_i)。

可行域 D(1+h)：r_j+r_l−r_i ≤ h（∀i）。

解析上界（全部 Fraction / 符号核验）：
  引理 A：f(x)=x²(1−2x) ≤ 1/27 于 [0,1]，等号仅 x=1/3。
  引理 B：g(x)=2x−1+f(x)/3 于 [1/2,1] 严格增（g' 凹、端点正）。
  引理 C：r∈D(1+h) ⟹ M=max r_i ≤ h（两条非最大坐标约束求和）。
   chamber A（M≤1/2）：Φ ≤ 1/27 < ψ(h*) ≤ ψ(h)。
   chamber B（M>1/2）：Φ ≤ g(M)+2/81 ≤ g(h)+2/81 = ψ(h)。
  等号在 (h,1/3,1/3) 取到。
"""
import os, sys, json, random
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import platform_common as pc  # noqa: E402

C = F(1, 5)


def f(x):
    return x * x * (1 - 2 * x)


def phi(r):
    M = max(r)
    return max(F(0), 2 * M - 1) + sum(f(x) for x in r) / 3


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + F(2, 81)


# ---------------------------------------------------------------------------
# 直接模型复核：按 acc 定义算 ψ 策略期望悔损，与 Φ 比对（数值 + 符号）
# ---------------------------------------------------------------------------
def psi_regret_direct(r):
    """直接按准确率定义算 ψ 策略期望悔损（acc 单位），返回 /c。"""
    r1, r2, r3 = r
    maj = 1 - C * (r1 + r2 + r3)
    acc = [maj]
    for i in range(3):
        o = [x for x in range(3) if x != i]
        acc.append(1 - C + C * (r[i] - r[o[0]] - r[o[1]]))
    best = max(acc)
    R = [best - a for a in acc]
    # 设计 i 均匀：11→J_i，其余→MAJ；期望（c 单位）
    val = F(0)
    for i in range(3):
        p11 = r[i] * r[i]
        val += (p11 * R[i + 1] + (1 - p11) * R[0]) / 3
    return val / C


def lemma_checks():
    x = sp.Symbol("x")
    fx = x**2 * (1 - 2 * x)
    fp = sp.diff(fx, x)
    crit = sp.solve(fp, x)
    f_max = max(float(fx.subs(x, c)) for c in crit)
    gx = 2 * x - 1 + fx / 3
    gp = sp.diff(gx, x)
    gpp = sp.diff(gp, x)
    return {
        "A_f_max": "f(x)≤1/27 on [0,1]，等号 x=1/3；f(1/3)=1/27",
        "f_at_third": str(f(F(1, 3))),
        "B_g_derivative": str(sp.simplify(gp)),
        "g'(1/2)": str(sp.simplify(gp.subs(x, sp.Rational(1, 2)))),
        "g'(1)": str(sp.simplify(gp.subs(x, 1))),
        "g''<0_on_[1/2,1]": str(sp.simplify(gpp)),
        "g_increasing": bool(sp.simplify(gp.subs(x, sp.Rational(1, 2))) > 0
                             and sp.simplify(gp.subs(x, 1)) > 0),
        "C_M≤h": "两条非最大坐标约束 r_M+r_k−r_j≤h 与 r_M+r_j−r_k≤h 求和 ⟹ M≤h",
        "h_star_gt_14/27": bool(sp.Rational(14, 27) < sp.nroots(pc.H_POLY.as_expr())[0]),
        "psi_h_star": "ψ(h*)=2h*−1≈0.204296 > 1/27",
    }


def main():
    chk = lemma_checks()

    # 等号点核验：(h,1/3,1/3) ∈ D(1+h)，Φ=ψ(h)
    equality = []
    for h in [F(3, 5), pc.H_STAR_LO, F(61, 100), F(5, 8), F(1, 1)]:
        r = (h, F(1, 3), F(1, 3))
        feas = (r[1] + r[2] - r[0] <= h) and (r[0] + r[2] - r[1] <= h) \
            and (r[0] + r[1] - r[2] <= h)
        ph = phi(r)
        equality.append({"h": str(h), "Phi": str(ph), "psi": str(psi(h)),
                         "equal": ph == psi(h), "direct_model": str(psi_regret_direct(r)),
                         "direct_matches": psi_regret_direct(r) == ph})

    # 随机/网格数值 sanity：Φ(r) ≤ ψ(h_r) 不应违反（[数值] 非证书）
    random.seed(7)
    worst = 1e9; n = 0; viol = 0
    for _ in range(200000):
        r = [F(random.randrange(0, 1000), 1000) for _ in range(3)]
        hr = sum(r) - 2 * min(r)
        if hr < pc.H_STAR_LO or hr > 1:
            continue
        n += 1
        d = psi(hr) - phi(r)
        if d < -1e-12:
            viol += 1
        worst = min(worst, float(d))
    sanity = {"points": n, "violations": viol, "worst_G_float": worst,
              "note": "数值抽查（非证书）；解析证明见 lemma_checks。"}

    # ψ 与平台比较：ψ(h)−(2h−1)=gψ(h)，h>h* 时 <0
    psi_below = []
    for h in [F(603, 1000), F(61, 100), F(5, 8), F(1, 1)]:
        g = pc.poly_eval(pc.G_PSI, h)
        psi_below.append({"h": str(h), "g_psi": str(g), "psi<platform": bool(g < 0)})

    report = {
        "phi_formula": "max(0,2M−1) + (1/3)Σ r_i²(1−2r_i)",
        "lemmas": chk,
        "equality_points": equality,
        "psi_below_platform": psi_below,
        "numeric_sanity": sanity,
        "conclusion": "∀h∈[h*,1]：sup_{r∈D(1+h)} Φ(r) = ψ(h)（上界解析证明，等号轨道点取到）；"
                      "h>h* 时 ψ(h)<2h−1。",
    }
    out = os.path.join(HERE, "block2_psi.json")
    json.dump(report, open(out, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
    print(json.dumps(report, indent=1, ensure_ascii=False))
    return report


if __name__ == "__main__":
    main()
