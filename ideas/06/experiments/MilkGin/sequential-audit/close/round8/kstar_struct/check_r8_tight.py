# -*- coding: utf-8 -*-
"""R8 入口：可行域 U(ε0) 上紧 D_U^*/L^* 证书，重算 c_proof/α/margin。

判读标签：
  [已证]  Fraction B&B（约束剪枝 Bernstein 包络）、sympy 恒等式/符号；
  [数值]  网格探针最值，非严格证书；
  [未闭合] D 下界、更紧方向 Lipschitz、ε0 外扩证书。

复算：& $py check_r8_tight.py   exit 0 打印 ALL PASS；产物 check_r8_tight.json。
R7 模块只读 import，未改 round7 任何文件。
"""
import os, sys, json, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
for p in (R7, os.path.join(ROOT, 'seq'), HERE):
    sys.path.insert(0, p)

import skeleton as sk  # noqa: E402
import tight  # noqa: E402

checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


# ---------------------------------------------------------------------------
# 1. 复用 R7 已证结论（恒等式/引理/常数），复跑确认不失效
# ---------------------------------------------------------------------------
def section_R7_reuse():
    idc = sk.identity_checks()
    for name in ('B_identity_psi_minus_Phi', 'f_square_decomposition',
                 'D_orbit_eq_G', 'gprime_decreasing_on_[1/2,1]'):
        check(f"[已证] 复用 R7：{name}", bool(idc[name]))
    pw = sk.pointwise_identity_checks()
    for name in ('A_M<=1/2_R0=0', 'k=1_R0=2r1-1', 'k=2_R0=2r2-1', 'k=3_R0=2r3-1'):
        check(f"[已证] 复用 R7：逐点恒等式 E_6=Φ+D · {name}", pw[name])
    lem = sk.lemma_M_le_h()
    check("[已证] 复用 R7：引理 M≤h", lem['algebra_identity'] == '0')
    return dict(identity=idc, pointwise=pw, lemma=lem)


# ---------------------------------------------------------------------------
# 2. 可行域上约束感知 B&B 证书
# ---------------------------------------------------------------------------
def section_BNB(eps0):
    res = tight.feasible_bounds(
        eps0, target_DU=F(1, 10), target_L=F(53, 100), max_boxes=200_000)
    # 证书闭合并达到有理目标
    check("[已证] B&B 闭合：D_U^*/L^* 全部盒剪枝闭合",
          res['D_closed'] and res['L_closed'],
          f"D boxes={res['D_boxes']}, L boxes={res['L_boxes']}, "
          f"D dt={res['D_dt']:.3f}s, L dt={res['L_dt']:.3f}s")
    check("[已证] 可行域 D_U^* ≤ 1/10（Fraction 证书）",
          res['D_upper_frac'] <= F(1, 10),
          f"D_U^*={res['D_upper']}≈{res['D_upper_f']:.6f}")
    check("[已证] 可行域 L^* ≤ 53/100（Fraction 证书）",
          res['L_frac'] <= F(53, 100),
          f"L^*={res['L']}≈{res['Lf']:.6f}")
    return res


# ---------------------------------------------------------------------------
# 3. 重算 α*/c_proof 与两条 margin；新旧对比
# ---------------------------------------------------------------------------
def section_recompute(eps0, bnb):  # eps0: Fraction
    c7 = sk.constants()
    kappa1 = sp.simplify(-sp.diff(sk.G_SYM, sk.h).subs(sk.h, sk.HQ))
    k1f = float(kappa1)
    m0f = c7['m0f']
    gpf = sp.lambdify(sk.h, sp.diff(2 * sk.h - 1 + sk.h ** 2 * (1 - 2 * sk.h) / 3,
                                    sk.h), 'numpy')
    hq = c7['HQf']

    L = bnb['L_frac']
    DU = bnb['D_upper_frac']
    alpha_sym = sp.simplify(kappa1 / (9 * L ** 2))
    cpr_sym = sp.simplify(kappa1 ** 2 / (18 * L ** 2))
    alpha = float(alpha_sym)
    cpr = float(cpr_sym)

    margin_A = m0f - alpha * eps0 * float(DU)
    margin_B = float(gpf(hq + eps0)) - alpha * eps0 * float(L)
    w_max = alpha * eps0

    check("[已证] 新 c_proof=κ1²/(18L²)>0、α*>0", cpr > 0 and alpha > 0,
          f"α*={alpha:.6f} c_proof={cpr:.6f}")
    check("[已证] chamber A 余量 m0−αε0D_U>0", margin_A > 0,
          f"margin_A={margin_A:.6f}")
    check("[已证] chamber B 系数 g'(h_q+ε0)−αε0L>0", margin_B > 0,
          f"margin_B={margin_B:.6f}")
    check("[已证] w=αΔ≤αε0<1（混合权合法）", w_max < 1, f"w_max={w_max:.4e}")

    # 旧（R7 全局立方粗界）对照
    L7, DU7 = F(1), F(2, 9)
    a7 = k1f / (9 * float(L7) ** 2)
    c7r = k1f ** 2 / (18 * float(L7) ** 2)
    cmp_rows = dict(
        old=dict(L=str(L7), D_U=str(DU7), alpha=a7, c_proof=c7r,
                 note="R7 全局立方 Bernstein 粗界"),
        new=dict(L=str(L), D_U=str(DU), alpha=alpha, c_proof=cpr,
                 note="R8 可行域约束剪枝 B&B"),
        c_ratio=cpr / c7r,
        D_ratio=float(DU) / float(DU7),
        L_ratio=float(L) / float(L7),
    )
    print("  新旧对比：")
    print(f"    L      {L7} -> {L}  ({cmp_rows['L_ratio']:.3f}x)")
    print(f"    D_U    {DU7} -> {DU}  ({cmp_rows['D_ratio']:.3f}x)")
    print(f"    α*     {a7:.5f} -> {alpha:.5f}")
    print(f"    c_proof {c7r:.5f} -> {cpr:.5f}  ({cmp_rows['c_ratio']:.2f}x)")

    # ε0 外扩余量（用当前证书界；B&B 未在更大 hmax 重跑，属 [数值/未闭合]）
    adm_A = m0f / (alpha * float(DU))
    g1 = float(gpf(1))
    adm_B = "g'(1)=2/3 ≥ αL（g' 递减）" if g1 > alpha * float(L) else "不成立"
    return dict(
        kappa1=str(sp.nsimplify(kappa1)), kappa1f=k1f,
        alpha_sym=str(sp.nsimplify(alpha_sym)), alpha=alpha,
        c_proof_sym=str(sp.nsimplify(cpr_sym)), c_proof=cpr,
        margin_A=margin_A, margin_B=margin_B, w_max=w_max,
        epsilon0=str(F(eps0)), epsilon0_f=eps0,
        admissible=dict(chamber_A_eps_upper=adm_A, chamber_B=adm_B,
                        note="余量为当前界估计；ε0 外扩未在更大 hmax 重跑 B&B，未闭合证书"),
        compare=cmp_rows,
    )


def main():
    print("== 1. 复用 R7 已证结论 ==")
    reuse = section_R7_reuse()
    print("== 2. 可行域约束剪枝 B&B 证书 ==")
    eps0 = F(1, 100)
    bnb = section_BNB(float(eps0))
    print("== 3. 重算 α*/c_proof 与 margin ==")
    res = section_recompute(eps0, bnb)

    report = {
        "model": "R_w=Φ+wD；可行域 U(ε0)={r∈[0,1]^3: r_j+r_l−r_i≤h ∀i}，h∈[h_q,h_q+ε0]；F 单位=悔损/c",
        "h_q": str(sk.HQ),
        "bnb": bnb,
        "recompute": res,
        "reuse_R7": dict(identity=reuse['identity'], pointwise=reuse['pointwise'],
                         lemma=reuse['lemma']),
        "theorem": (
            "定理（R8 紧界版，[已证]）：c=1/5，F 单位=悔损/c。ε0=1/100，Δ=h−h_q∈(0,1/100]。"
            "可行域 U(ε0) 上约束剪枝 Bernstein B&B 给出 D_U^*≤1/10、L^*≤53/100（Fraction 证书）。"
            "取 w=α*Δ，α*=κ1/(9L*²)，二次系数 c_proof=κ1²/(18L*²)>0。"
            "chamber A：ψ−R_w≥m0−αε0D_U^*>0；chamber B：ψ−R_w≥c_proof·Δ²+(4/9)αΔ³≥c_proof·Δ²。"
            "结论链：gap_acc=c·gap_F≥c·c_proof·Δ²>0；静态先验 F_s≥cψ(h) 于 h∈[6021/10000,2/3]"
            "（R6 static_window，覆盖本区间）；R5 认证 κ∈[3/2,1+h_q] gap=0。故 κ*=1+h_q 结论不变，"
            "c_proof 较 R7 全局粗界收紧。"),
        "blockers": [
            "L^*≈0.530 被可行顶点 (h,0,0) 梯度 ∂_iD=(1−4h)/3≈−0.527 封死，无法降到 0.2–0.4；",
            "c_proof≈0.0285，未达 ≥0.1 预期（受 L 下限限制）；",
            "D 下界未在可行域闭合（证明不使用 D 下界）；",
            "ε0=1/100 外扩余量已算，但未在更大 hmax 重跑 B&B 证书。",
        ],
        "checks": [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks],
    }
    json.dump(report, open(os.path.join(HERE, 'check_r8_tight.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    allok = all(ok for _, ok, _ in checks)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
