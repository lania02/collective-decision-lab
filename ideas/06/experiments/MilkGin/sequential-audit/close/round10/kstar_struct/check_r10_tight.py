# -*- coding: utf-8 -*-
"""R10 入口：ε0 先验窗突破复核 + 窗内外扩严格 Fraction 证书。

任务（方向 4，R10）：
(a) 定位 h≤2/3 在 κ*=1+h_q 证明链中的作用点；
(b) 给出先验窗内可闭合的新严格 ε0 与 c_proof（精确有理证书，Fraction B&B）；
(c) 复算 R9 常数，证书链可独立复算（只读复用 round9 模块，不改 round5–round9）。

判读标签：
  [已证]  Fraction Bernstein B&B、sympy 精确符号比较（Q(√105) 内符号判定）；
  [数值]  仅探针（probe_prior_lp.py），不进证明链；
  [未闭合] 超出 R6 静态先验窗 [h*,2/3] 的条带，结论链不闭合。

复算：& $py check_r10_tight.py   exit 0 打印 ALL PASS；产物 check_r10_tight.json。
"""
import os, sys, json, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R9 = os.path.normpath(os.path.join(HERE, '..', '..', 'round9', 'kstar_struct'))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
for p in (R9, R7, os.path.join(ROOT, 'seq'), HERE):
    sys.path.insert(0, p)

import skeleton as sk  # noqa: E402
import tight_r9 as t9  # noqa: E402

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
# 2. R9 三区间常数复算（只读复用 round9 模块，与 round9 json 对账）
# ---------------------------------------------------------------------------
def section_R9_replay():
    r9_json = os.path.join(R9, 'check_r9_tight.json')
    rec = json.load(open(r9_json, encoding='utf-8'))
    out = {}
    for key, case in rec['cases'].items():
        cfg = case['case']
        eps = F(cfg['eps0']); hmax = F(cfg['hmax'])
        tLM = F(cfg['target_LM']); tLu = F(cfg['target_Luv'])
        t0 = time.time()
        b = t9.feasible_bounds(hmax, target_DU=F(1, 10), target_LM=tLM,
                               target_Luv=tLu)
        dt = time.time() - t0
        recorded = case['bnb']
        ok = (b['D_upper'] == recorded['D_upper'] and
              b['L_M'] == recorded['L_M'] and b['L_uv'] == recorded['L_uv'] and
              b['D_closed'] == recorded['D_closed'] and
              b['L_M_closed'] == recorded['L_M_closed'] and
              b['L_uv_closed'] == recorded['L_uv_closed'])
        check(f"[已证] R9 复算对账 {key}", ok,
              f"D_U={b['D_upper']} L_M={b['L_M']} L_uv={b['L_uv']} ({dt:.1f}s)")
        out[key] = dict(bnb=b, match=bool(ok), chain_covered=case['chain_covered'])
    return out


# ---------------------------------------------------------------------------
# 3. R10 证书区间
# ---------------------------------------------------------------------------
# (key, eps0, hmax 有理保守上界, target_LM, target_Luv, primary, chain)
CASES = [
    # 主证书：先验窗内最大单位分数 ε0=1/32（h_q+1/32≈0.666540 < 2/3）
    dict(key='eps0_1/32', eps0=F(1, 32), hmax=F(3333, 5000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=True, chain=True),
    # 窗内中间档（复验）
    dict(key='eps0_1/33', eps0=F(1, 33), hmax=F(666, 1000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=True),
    dict(key='eps0_1/34', eps0=F(1, 34), hmax=F(666, 1000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=True),
    # 窗外档：B&B 界照算，但静态先验窗不覆盖，结论链不闭合（障碍记录）
    dict(key='eps0_1/31', eps0=F(1, 31), hmax=F(167, 250),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
    dict(key='eps0_1/30', eps0=F(1, 30), hmax=F(669, 1000),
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
    rec = dict(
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
        cpr_gt_1_10=bool(sp.simplify(cpr - sp.Rational(1, 10)).is_positive),
    )
    return rec


def main():
    print("== 1. 复用 R7 已证结论 ==")
    reuse = section_R7_reuse()

    print("\n== 2. R9 三区间常数复算对账 ==")
    r9 = section_R9_replay()

    print("\n== 3. R10 证书区间 ==")
    results = {}
    for case in CASES:
        eps, hmax = case['eps0'], case['hmax']
        print(f"\n-- ε0={case['key']} hmax={hmax} --")
        # hmax ≥ h_q+ε0（精确根式）
        diff_hmax = sp.simplify(sp.Rational(hmax) - HQ - sp.Rational(eps))
        check(f"[已证] hmax={hmax} ≥ h_q+ε0", bool(diff_hmax >= 0),
              f"hmax−(h_q+ε0)={diff_hmax}")
        # 先验窗覆盖：h_q+ε0 < 2/3（精确根式）
        cov = bool(sp.simplify(HQ + sp.Rational(eps) - HI) < 0)
        slack = sp.simplify(HI - HQ - sp.Rational(eps))
        if case['chain']:
            check("[已证] h_q+ε0 < 2/3（R6 静态先验窗覆盖，结论链可用）", cov,
                  f"h_q+ε0={float(HQ + eps):.6f} slack={float(slack):.6f}")
        else:
            check("[未闭合] h_q+ε0 ≥ 2/3（先验窗不覆盖，B&B 界不进结论链）", not cov,
                  f"h_q+ε0={float(HQ + eps):.6f} slack={float(slack):.6f}")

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
        check("[已证] w=αΔ≤αε0<1（混合权合法）", rec['w_lt_1'],
              f"w_max={rec['w_max']:.4e}")
        results[case['key']] = dict(case={k: str(v) for k, v in case.items()},
                                    rec=rec, chain_covered=bool(case['chain'] and cov))

    # 先验窗解析天花板
    ceiling = sp.simplify(HI - HQ)
    check("[已证] 先验窗解析天花板 ε0 ≤ 2/3−h_q=(11−√105)/24",
          bool(ceiling > 0), f"≈{float(ceiling):.6f}")

    report = {
        "model": "R_w=Φ+wD；可行域 U(hmax)={r∈[0,1]^3: r_j+r_l−r_i≤hmax}；扇区 S_k 与 "
                 "chamber B (r_k≥1/2) 剪枝；F 单位=悔损/c。",
        "h_q": str(HQ),
        "prior_window": {"lo": "6021/10000", "hi": "2/3",
                          "note": "R6 轨道先验 λ_h 上 960 条纯静态策略 gap'=E_s−ψ≥0 的认证区间；"
                                  "h>2/3 两条见证策略 gap' 转负（根 2/3），先验下界 F_s≥ψ(h) 不再认证。"},
        "reuse_R7": dict(identity=reuse['identity'], pointwise=reuse['pointwise'],
                         lemma=reuse['lemma']),
        "R9_replay": {k: dict(match=v['match'], chain_covered=v['chain_covered'],
                              bnb={kk: v['bnb'][kk] for kk in
                                   ('D_upper', 'L_M', 'L_uv', 'D_closed', 'L_M_closed', 'L_uv_closed')})
                      for k, v in r9.items()},
        "cases": results,
        "ceiling": {"expr": str(ceiling), "float": float(ceiling),
                     "note": "现有 R6 轨道先验窗允许的最大 ε0；单位分数最大可达 1/32。"},
        "theorem": (
            "定理（R10 窗内外扩版，[已证]）：c=1/5，F 单位=悔损/c。主证书 ε0=1/32，"
            "Δ=h−h_q∈(0,1/32]。可行域 Bernstein B&B（扇区+chamber B 剪枝）严格给出 "
            "D_U^*=19/192、L_M^*=1751/3072、L_uv^*=829/3072。取 w=α*Δ，"
            "α*=κ1/(9 L_uv²)，κ1=√105/27，二次系数 c_proof=κ1²/(18 L_uv²)="
            "18350080/166999563≈0.109881>0.1。chamber A：ψ−R_w≥m0−αε0D_U^*>0；"
            "chamber B：ψ−R_w≥c_proof·Δ²+(4/9)αΔ³≥c_proof·Δ²。"
            "结论链：gap_acc=c·gap_F≥c·c_proof·Δ²>0；静态先验 F_s≥cψ(h) 于 "
            "h∈[6021/10000,2/3]（R6 static_window）覆盖 [h_q,h_q+1/32]；"
            "R5 认证 κ∈[3/2,1+h_q] gap=0。κ*=1+h_q 结论不变。"),
        "blockers": [
            "先验窗天花板：ε0≤(11−√105)/24≈0.031377；1/31 及以上超出 R6 轨道先验窗，"
            "局部 B&B 常数虽闭合，但静态侧下界 F_s≥ψ(h) 无认证，结论链不闭合。",
            "条带 [2/3, h_q+ε0] 的静态侧下界：现有认证族仅覆盖 h∈[0.82,1.00]（R9 静态对偶 II 档）"
            "与单点 1.72；轨道先验在 2/3 转负；数值 LP 探针（probe_prior_lp.py，非证书）"
            "在 h=0.667/0.669/0.675 的最优先验值已低于 ψ（−5e-6/−3.3e-5/−3.88e-4）。",
            "M 槽解析下限 (4h−1)/3 随 hmax 增大；L_M 不进 c_proof，仅核验 margin_B。",
            "uv 槽整段一致界 L_uv；分段局部 L(h) 证书未做（与先验窗障碍正交）。",
        ],
        "checks": [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks],
    }
    json.dump(report, open(os.path.join(HERE, 'check_r10_tight.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    allok = all(ok for _, ok, _ in checks)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == '__main__':
    main()
