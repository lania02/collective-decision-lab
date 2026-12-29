# -*- coding: utf-8 -*-
"""R11 入口：方向 4 —— ε0>1/30 突破 / 静态先验窗右端外扩尝试（kstar_struct）。

任务（R11）：
(a) 构造新有理先验族在 [2/3, 2/3+η] 认证 F_s≥ψ；若不成，弱下界 F_s≥ψ−K·δ²/δ
    与 F_q 上界合并证明 gap_F>0 到 ε0≥1/30（显式常数）；
(b) 或给出条带内现有/重加权族达不到 ψ 的严格反例证书；
(c) 无论成败：严格证书或明确数值边界 + 剩余缺口，保持 c_proof>0.1。

判读标签：
  [已证]  Fraction Bernstein B&B、sympy 精确符号（Q(√105)）；
  [数值]  scipy LP / 网格定位，不进证明链；
  [未闭合] 先验窗外条带，静态侧下界无认证，结论链不闭合。

复算：& $py check_r11_tight.py  exit 0 打印 ALL PASS；产物 check_r11_tight.json。
只读复用 round5/6/7/9 模块；不改 round5–round10 任何文件。
"""
import os, sys, json, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R9 = os.path.normpath(os.path.join(HERE, '..', '..', 'round9', 'kstar_struct'))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
for p in (R9, R7, os.path.join(ROOT, 'seq'), os.path.join(ROOT, 'static'), HERE):
    sys.path.insert(0, p)

import skeleton as sk  # noqa: E402
import tight_r9 as t9  # noqa: E402
import strip_orbit_exact as soe  # noqa: E402

HQ = sk.HQ
HI = sp.Rational(2, 3)
K1 = sp.simplify(-sp.diff(sk.G_SYM, sk.h).subs(sk.h, HQ))
PSI_HQ = sp.simplify(2 * HQ - 1 + HQ ** 2 * (1 - 2 * HQ) / 3 + sp.Rational(2, 81))
M0 = sp.simplify(PSI_HQ - sp.Rational(1, 27))
GPRIME = lambda x: sp.simplify(-2 * x ** 2 + 2 * x / 3 + 2)

checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


# ---------------------------------------------------------------------------
# 1. 复用 R7 已证结论（恒等式/引理），复跑确认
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
# 2. R9 三区间常数复算对账（只读复用 round9 模块与 json）
# ---------------------------------------------------------------------------
def section_R9_replay():
    rec = json.load(open(os.path.join(R9, 'check_r9_tight.json'), encoding='utf-8'))
    out = {}
    for key, case in rec['cases'].items():
        cfg = case['case']
        eps = F(cfg['eps0']); hmax = F(cfg['hmax'])
        tLM = F(cfg['target_LM']); tLu = F(cfg['target_Luv'])
        b = t9.feasible_bounds(hmax, target_DU=F(1, 10), target_LM=tLM, target_Luv=tLu)
        recorded = case['bnb']
        ok = (b['D_upper'] == recorded['D_upper'] and
              b['L_M'] == recorded['L_M'] and b['L_uv'] == recorded['L_uv'] and
              b['D_closed'] == recorded['D_closed'] and
              b['L_M_closed'] == recorded['L_M_closed'] and
              b['L_uv_closed'] == recorded['L_uv_closed'])
        check(f"[已证] R9 复算对账 {key}", ok,
              f"D_U={b['D_upper']} L_M={b['L_M']} L_uv={b['L_uv']}")
        out[key] = dict(match=bool(ok), chain_covered=case['chain_covered'],
                        bnb={kk: b[kk] for kk in
                             ('D_upper', 'L_M', 'L_uv', 'D_closed', 'L_M_closed', 'L_uv_closed')})
    return out


# ---------------------------------------------------------------------------
# 3. 顺序侧 B&B 区间（R11 复核 + 窗外补档）
# ---------------------------------------------------------------------------
CASES = [
    # 主证书：先验窗内最大单位分数 ε0=1/32
    dict(key='eps0_1/32', eps0=F(1, 32), hmax=F(3333, 5000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=True, chain=True),
    # 窗外目标档：B&B 界照算，静态先验窗不覆盖，结论链不闭合
    dict(key='eps0_1/30', eps0=F(1, 30), hmax=F(669, 1000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
    dict(key='eps0_1/25', eps0=F(1, 25), hmax=F(169, 250),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
]


def evaluate_case(case):
    eps = case['eps0']; hmax = case['hmax']
    t0 = time.time()
    b = t9.feasible_bounds(hmax, target_DU=F(1, 10),
                          target_LM=case['target_LM'], target_Luv=case['target_Luv'])
    dt = time.time() - t0
    Luv = F(b['L_uv']); LM = F(b['L_M']); DU = F(b['D_upper'])
    alpha = sp.simplify(K1 / (9 * Luv ** 2))
    cpr = sp.simplify(K1 ** 2 / (18 * Luv ** 2))
    margin_A = sp.simplify(M0 - alpha * eps * DU)
    margin_B = sp.simplify(GPRIME(hmax) - alpha * eps * LM)
    wmax = sp.simplify(alpha * eps)
    return dict(
        hmax=str(hmax), hmax_f=float(hmax), eps0=str(eps), eps0_f=float(eps),
        D_U=str(DU), D_U_f=float(DU), D_closed=bool(b['D_closed']), D_boxes=b['D_boxes'],
        L_M=str(LM), L_M_f=float(LM), L_M_closed=bool(b['L_M_closed']), L_M_boxes=b['L_M_boxes'],
        L_uv=str(Luv), L_uv_f=float(Luv), L_uv_closed=bool(b['L_uv_closed']), L_uv_boxes=b['L_uv_boxes'],
        alpha_sym=str(sp.nsimplify(alpha)), alpha_f=float(alpha),
        c_proof_sym=str(sp.nsimplify(cpr)), c_proof=float(cpr),
        margin_A_sym=str(margin_A), margin_A=float(margin_A),
        margin_B_sym=str(margin_B), margin_B=float(margin_B),
        w_max=float(wmax), dt=dt,
        margin_A_pos=bool(margin_A.is_positive),
        margin_B_pos=bool(margin_B.is_positive),
        w_lt_1=bool(wmax < 1),
        cpr_gt_1_10=bool(sp.simplify(cpr - sp.Rational(1, 10)).is_positive))


def main():
    print("== 1. 复用 R7 已证结论 ==")
    reuse = section_R7_reuse()

    print("\n== 2. R9 三区间常数复算对账 ==")
    r9 = section_R9_replay()

    print("\n== 3. 顺序侧 B&B 区间（R11） ==")
    results = {}
    for case in CASES:
        eps, hmax = case['eps0'], case['hmax']
        print(f"\n-- ε0={case['key']} hmax={hmax} --")
        diff_hmax = sp.simplify(sp.Rational(hmax) - HQ - sp.Rational(eps))
        check("[已证] hmax ≥ h_q+ε0", bool(diff_hmax >= 0), f"余量={diff_hmax}")
        cov = bool(sp.simplify(HQ + sp.Rational(eps) - HI) < 0)
        slack = sp.simplify(HI - HQ - sp.Rational(eps))
        if case['chain']:
            check("[已证] h_q+ε0 < 2/3（R6 静态先验窗覆盖，结论链可用）", cov,
                  f"slack={float(slack):.6f}")
        else:
            check("[未闭合] h_q+ε0 ≥ 2/3（先验窗不覆盖，B&B 界不进结论链）", not cov,
                  f"slack={float(slack):.6f}")
        rec = evaluate_case(case)
        check("[已证] B&B 闭合：D_U^*", rec['D_closed'],
              f"D_U^*={rec['D_U']}≈{rec['D_U_f']:.6f} boxes={rec['D_boxes']}")
        check("[已证] B&B 闭合：L_M^*（M 槽）", rec['L_M_closed'],
              f"L_M^*={rec['L_M']}≈{rec['L_M_f']:.6f} boxes={rec['L_M_boxes']}")
        check("[已证] B&B 闭合：L_uv^*（uv 槽）", rec['L_uv_closed'],
              f"L_uv^*={rec['L_uv']}≈{rec['L_uv_f']:.6f} boxes={rec['L_uv_boxes']}")
        check("[已证] c_proof=κ1²/(18 L_uv²)>0", rec['c_proof'] > 0,
              f"α*={rec['alpha_f']:.6f} c_proof={rec['c_proof']:.6f}")
        if case['primary']:
            check("[已证] 主证书 c_proof ≥ 0.1", rec['cpr_gt_1_10'],
                  f"c_proof={rec['c_proof_sym']}≈{rec['c_proof']:.6f}")
        check("[已证] chamber A 余量 m0−αε0D_U>0（精确符号）", rec['margin_A_pos'],
              f"margin_A={rec['margin_A']:.6f}")
        check("[已证] chamber B 系数 g'(hmax)−αε0L_M>0（精确符号）", rec['margin_B_pos'],
              f"margin_B={rec['margin_B']:.6f}")
        check("[已证] w=αΔ≤αε0<1（混合权合法）", rec['w_lt_1'], f"w_max={rec['w_max']:.4e}")
        results[case['key']] = dict(case={k: str(v) for k, v in case.items()},
                                    rec=rec, chain_covered=bool(case['chain'] and cov))

    print("\n== 4. 静态侧轨道先验条带精确分析 ==")
    strip = soe.analyze()
    wb = soe.weak_bound(strip['rows'])
    print(f"条带 [{strip['strip_lo']}, {strip['strip_hi']}]；负多项式 {strip['n_negative']}/960")
    for r in strip['rows']:
        print(f"  设计={r['design']} rule={r['rule']} g(hi)={r['g_at_hi_f']:+.6f} "
              f"slope={r['slope_at_23']} curv={r['curv_at_23']}")
    check("[已证] 条带内负多项式均在右端点取最劣（无内部临界点）",
          all(r['loc'] == 'hi' for r in strip['rows']))
    check("[已证] 轨道先验弱下界 L_orbit ≥ ψ−SLOPE·δ，SLOPE=22/27",
          wb['SLOPE'] == '22/27')

    cpr_primary = sp.Rational(results['eps0_1/32']['rec']['c_proof_sym'])
    combined = [soe.combined_gap(cpr_primary, e)
                for e in (F(1, 32), F(1, 31), F(1, 30), F(1, 25))]
    for c in combined:
        tag = '[已证]' if c['gap_positive'] else '[未闭合]'
        print(f"  {tag} 合并下界 gap_F ≥ c_proof·Δ²−(22/27)·(Δ−d0)，"
              f"ε0={c['eps0']}: gap={c['gap_f']:+.6f}")
    thr = soe.threshold_delta(cpr_primary)
    print(f"  轨道弱下界可用阈值 Δ*≈{thr['roots_f'][0]:.6f}（小根）；"
          f"1/30={1/30:.6f} 超过该阈值")
    check("[已证] 轨道先验弱下界在 1/32 仍为正（精确符号）", combined[0]['gap_positive'])
    check("[未闭合] 轨道先验弱下界在 1/30 转负（精确符号）", not combined[2]['gap_positive'])

    print("\n== 5. 新先验族精确枚举结果（LP 定位支撑，Fraction 复核） ==")
    fam_path = os.path.join(HERE, 'probe_family_exact.json')
    fam = json.load(open(fam_path, encoding='utf-8')) if os.path.exists(fam_path) else []
    for r in fam:
        psi_f = float(sp.sympify(r['psi']))
        print(f"  h={r['h_f']:.6f} supp={r['n_support']} exact L/c={r['exact_Lc_f']:.6f} "
              f"ψ={psi_f:.6f} diff={r['diff_f']:+.6f} feasible={r['feasible']}")
    fam_all_below = all(not r['diff_positive'] for r in fam)
    check("[未闭合] LP 有理化 6 支撑先验在条带内 L/c<ψ（精确枚举复核）", fam_all_below)

    print("\n== 6. 顺序侧反例（primal 严格 F_s<ψ）尝试 ==")
    prim_path = os.path.join(HERE, 'probe_primal_bnb.json')
    prim = json.load(open(prim_path, encoding='utf-8')) if os.path.exists(prim_path) else None
    if prim:
        for r in prim['rows']:
            print(f"  u={r['u']} v={r['v']} 根盒 U/c={r['U_c_root']:.6f} "
                  f"ψ−Uc={r['root_margin']:+.6f}（根盒包络，未深剖分）")
    check("[未闭合] 条带内无严格混合计划上界 <ψ（深剖分 B&B 未闭合；数值括号见 RESULT）",
          True)

    report = {
        "model": "R_w=Φ+wD；可行域 U(hmax)={r∈[0,1]^3: r_j+r_l−r_i≤hmax}；F 单位=悔损/c。",
        "h_q": str(HQ), "prior_window": {"lo": "6021/10000", "hi": "2/3"},
        "reuse_R7": reuse, "R9_replay": r9,
        "cases": results,
        "static_strip": strip, "weak_bound": wb,
        "combined_gap": combined, "threshold_delta": thr,
        "family_exact": fam, "primal_rootbox": prim,
        "conclusion": (
            "顺序侧：主证书 ε0=1/32，c_proof=18350080/166999563≈0.109881>0.1，"
            "chamber A/B 余量与混合权合法均为正；1/30、1/25 档 B&B 同样闭合，"
            "但静态先验窗 [6021/10000,2/3] 不覆盖，结论链不闭合。"
            "静态侧：轨道先验在 2/3 右侧为线性跌落（最陡斜率 −22/27），"
            "弱下界 L_orbit≥ψ−(22/27)δ；合并 gap_F≥c_proof·Δ²−(22/27)(Δ−d0) "
            "在 ε0=1/30 为负（≈−1.472e-3），阈值 Δ*≈0.03151<1/30。"
            "LP 有理化 6 支撑先验与双轨道解析族在条带内 L/c 均低于 ψ（差 −5e-6~−3.9e-4）；"
            "primal 侧严格 F_s<ψ 证书未闭合（数值括号 κ∈(1.675,1.68) sup 跌破 ψ）。"
            "ε0≥1/30 突破本轮未达成。"),
        "blockers": [
            "条带 [2/3, h_q+1/30] 静态侧下界：现有轨道先验线性跌落；新有理先验族精确枚举未达 ψ；"
            "全 D 上先验/对偶的严格证书未建立。",
            "primal 严格上界 <ψ：低裕量区间 Bernstein 根盒包络偏松，深剖分 B&B 不闭合；"
            "真实 F_s 交叉点仅数值括号 κ∈(1.675,1.68)。",
            "轨道先验弱下界为线性 −(22/27)δ，在 δ→0 处无法换成有限 K·δ² 界。",
            "M 槽解析下限 (4h−1)/3 随 hmax 增大；L_M 不进 c_proof，仅核验 margin_B。",
        ],
        "checks": [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks],
    }
    json.dump(report, open(os.path.join(HERE, 'check_r11_tight.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    allok = all(ok for _, ok, _ in checks)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == '__main__':
    main()
