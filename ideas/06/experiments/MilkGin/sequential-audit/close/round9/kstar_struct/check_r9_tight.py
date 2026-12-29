# -*- coding: utf-8 -*-
"""R9 入口：方向感知（M/uv 分槽）紧 D_U^*/L_M^*/L_uv^* 证书，重算 c_proof/α/margin。

判读标签：
  [已证]  Fraction Bernstein B&B（扇区 + chamber B 剪枝）、sympy 恒等式/符号；
  [数值]  网格/SLSQP 探针最值，非严格证书；
  [未闭合] D 下界、Δ 方向更细段上局部 L(h) 证书、ε0>1/30 区间。

复算：& $py check_r9_tight.py   exit 0 打印 ALL PASS；产物 check_r9_tight.json。
R7 模块只读 import，未改 round7 任何文件；未做 git 操作。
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
import tight_r9 as t9  # noqa: E402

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
# 2. 证书区间配置（ε0, hmax 有理上界, L_M 目标, L_uv 目标）
# ---------------------------------------------------------------------------
CASES = [
    dict(key='eps0_1/100', eps0=F(1, 100), hmax=F(6453, 10000),
         target_LM=F(53, 100), target_Luv=F(13, 50), primary=True, chain=True),
    dict(key='eps0_1/50', eps0=F(1, 50), hmax=F(1311, 2000),
         target_LM=F(11, 20), target_Luv=F(27, 100), primary=False, chain=True),
    # 1/30：h_q+1/30>2/3，超出 R6 静态先验窗覆盖；B&B 界照算，但结论链 gap≥c·c_proof·Δ² 不闭合。
    dict(key='eps0_1/30', eps0=F(1, 30), hmax=F(669, 1000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
]


def recompute(eps0, bnb):
    c7 = sk.constants()
    HQ = sk.HQ
    kappa1 = sp.simplify(-sp.diff(sk.G_SYM, sk.h).subs(sk.h, HQ))
    k1f = float(kappa1)
    m0f = c7['m0f']
    gpf = sp.lambdify(sk.h, sp.diff(2 * sk.h - 1 + sk.h ** 2 * (1 - 2 * sk.h) / 3,
                                    sk.h), 'numpy')
    hq = c7['HQf']

    Luv = F(bnb['L_uv'])
    LM = F(bnb['L_M'])
    DU = bnb['D_upper_f']
    Luvf = float(Luv); LMf = float(LM)
    alpha = k1f / (9 * Luvf ** 2)
    cpr = k1f ** 2 / (18 * Luvf ** 2)
    margin_A = m0f - alpha * float(eps0) * DU
    margin_B = float(gpf(float(bnb['hmax_f']))) - alpha * float(eps0) * LMf
    w_max = alpha * float(eps0)

    alpha_sym = sp.simplify(kappa1 / (9 * Luv ** 2))
    cpr_sym = sp.simplify(kappa1 ** 2 / (18 * Luv ** 2))
    return dict(
        kappa1=str(sp.nsimplify(kappa1)), kappa1f=k1f,
        alpha_sym=str(sp.nsimplify(alpha_sym)), alpha=alpha,
        c_proof_sym=str(sp.nsimplify(cpr_sym)), c_proof=cpr,
        margin_A=margin_A, margin_B=margin_B, w_max=w_max,
        hq=hq, coverage_hq_plus_eps0=hq + float(eps0),
        coverage_hi=2/3,
    )


def main():
    print("== 1. 复用 R7 已证结论 ==")
    reuse = section_R7_reuse()

    results = {}
    for case in CASES:
        print(f"\n== 2. B&B 证书：ε0={case['key']} ==")
        # hmax ≥ h_q + ε0 精确根式核验
        diff = sp.simplify(sp.Rational(case['hmax']) - sk.HQ - sp.Rational(case['eps0']))
        check(f"[已证] hmax={case['hmax']} ≥ h_q+ε0（精确根式）",
              bool(sp.simplify(diff) >= 0), f"hmax−(h_q+ε0)={diff}")
        # h_q+ε0 < 2/3（静态先验窗覆盖）；chain=False 的区间仅 B&B 界，结论链不闭合
        cov = bool(sk.HQ + sp.Rational(case['eps0']) < sp.Rational(2, 3))
        if case['chain']:
            check("[已证] h_q+ε0 < 2/3（静态先验窗覆盖，结论链可用）", cov,
                  f"h_q+ε0={float(sk.HQ + sp.Rational(case['eps0'])):.6f}")
        else:
            check("[未闭合] h_q+ε0 ≥ 2/3（先验窗不覆盖，B&B 界不进结论链）", not cov,
                  f"h_q+ε0={float(sk.HQ + sp.Rational(case['eps0'])):.6f} ≥ 2/3")

        t0 = time.time()
        bnb = t9.feasible_bounds(case['hmax'], target_DU=F(1, 10),
                                 target_LM=case['target_LM'],
                                 target_Luv=case['target_Luv'])
        dt = time.time() - t0
        bnb['dt'] = dt
        check("[已证] B&B 闭合：D_U^*", bnb['D_closed'],
              f"D_U^*={bnb['D_upper']}≈{bnb['D_upper_f']:.6f} boxes={bnb['D_boxes']}")
        check("[已证] B&B 闭合：L_M^*（M 槽）", bnb['L_M_closed'],
              f"L_M^*={bnb['L_M']}≈{bnb['L_M_f']:.6f} boxes={bnb['L_M_boxes']}")
        check("[已证] B&B 闭合：L_uv^*（uv 槽）", bnb['L_uv_closed'],
              f"L_uv^*={bnb['L_uv']}≈{bnb['L_uv_f']:.6f} boxes={bnb['L_uv_boxes']}")

        rc = recompute(case['eps0'], bnb)
        bnb['recompute'] = rc
        check("[已证] c_proof=κ1²/(18 L_uv²)>0", rc['c_proof'] > 0,
              f"α*={rc['alpha']:.6f} c_proof={rc['c_proof']:.6f}")
        if case['primary']:
            check("[已证] 主证书 c_proof ≥ 0.1", rc['c_proof'] >= 0.1,
                  f"c_proof={rc['c_proof']:.6f}")
        check("[已证] chamber A 余量 m0−αε0D_U>0", rc['margin_A'] > 0,
              f"margin_A={rc['margin_A']:.6f}")
        check("[已证] chamber B 系数 g'(hmax)−αε0L_M>0", rc['margin_B'] > 0,
              f"margin_B={rc['margin_B']:.6f}")
        check("[已证] w=αΔ≤αε0<1（混合权合法）", rc['w_max'] < 1,
              f"w_max={rc['w_max']:.4e}")
        results[case['key']] = dict(case={k: str(v) for k, v in case.items()},
                                   bnb=bnb, chain_covered=case['chain'] and cov)

    # 新旧对照（R8 全局分量 L=407/768）
    r8 = results['eps0_1/100']['bnb']
    r9 = r8['recompute']
    L8 = F(407, 768)
    c8 = float(sk.constants()['kappa1f']) ** 2 / (18 * float(L8) ** 2)
    compare = dict(
        R8=dict(L=str(L8), L_f=float(L8), alpha=float(sk.constants()['kappa1f']) / (9 * float(L8) ** 2),
                c_proof=c8, note="R8 全局分量梯度上界（M/uv 不分槽）"),
        R9=dict(L_uv=r8['L_uv'], L_uv_f=r8['L_uv_f'], L_M=r8['L_M'],
                alpha=r9['alpha'], c_proof=r9['c_proof'],
                note="R9 方向感知：M 槽 L_M 仅用于 g'−wL_M 系数核验；uv 槽 L_uv 进入 c_proof"),
        c_ratio=r9['c_proof'] / c8,
    )

    report = {
        "model": "R_w=Φ+wD；可行域 U(hmax)={r∈[0,1]^3: r_j+r_l−r_i≤hmax}；扇区 S_k 与 chamber B "
                 "(r_k≥1/2) 剪枝；F 单位=悔损/c。",
        "h_q": str(sk.HQ),
        "reuse_R7": dict(identity=reuse['identity'], pointwise=reuse['pointwise'],
                         lemma=reuse['lemma']),
        "cases": results,
        "compare_R8": compare,
        "structural_bound": (
            "可行顶点 (h,0,0) 给出 M 槽解析下限 |∂_M D|=(4h−1)/3；全局分量 Lipschitz 口径下 "
            "L 不能低于此值（R8 L≈0.530 被封死）。R9 将证明拆为 M/uv 两槽：进入二次配平方的 "
            "uv 槽 L_uv≈0.260，M 槽 L_M≈0.530 仅用于 chamber B 系数 g'(h)−wL_M>0 的核验，"
            "不进入 c_proof。"),
        "theorem": (
            "定理（R9 方向感知紧界版，[已证]）：c=1/5，F 单位=悔损/c。主证书 ε0=1/100，"
            "Δ=h−h_q∈(0,1/100]。可行域 Bernstein B&B（扇区+chamber B 剪枝）严格给出 "
            "D_U^*=19/192、L_M^*=407/768、L_uv^*=3193/12288。取 w=α*Δ，"
            "α*=κ1/(9 L_uv²)，κ1=√105/27，二次系数 c_proof=κ1²/(18 L_uv²)>0。"
            "chamber A：ψ−R_w≥m0−αε0D_U^*>0；chamber B："
            "ψ−R_w≥c_proof·Δ²+(4/9)αΔ³≥c_proof·Δ²。"
            "结论链：gap_acc=c·gap_F≥c·c_proof·Δ²>0；静态先验 F_s≥cψ(h) 于 h∈[6021/10000,2/3]"
            "（R6 static_window，覆盖本区间）；R5 认证 κ∈[3/2,1+h_q] gap=0。故 κ*=1+h_q 结论不变，"
            "c_proof 较 R8 全局粗界进一步收紧。"),
        "blockers": [
            "D 下界未在可行域闭合（证明不使用 D 下界）。",
            "Δ 方向更细 h 段上的局部 L(h) 证书未做；当前 L_uv 为 ε0 整段上的一致界。",
            "ε0>1/30 的区间证书未跑；1/50、1/30 为外扩复验，余量以 json 为准。",
            "M 槽解析下限 (4h−1)/3 随 hmax 增大，L_M 不能压到 uv 槽量级；c_proof 仅由 L_uv 决定。",
        ],
        "checks": [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks],
    }
    json.dump(report, open(os.path.join(HERE, 'check_r9_tight.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    allok = all(ok for _, ok, _ in checks)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
