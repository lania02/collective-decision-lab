# -*- coding: utf-8 -*-
"""R12 方向4 入口：ε0≥1/30 突破 / 静态先验窗右端延展。

R18 更正（2026-12-29）：第 5 节路线(c) 的固定先验 P0 只按旧 floor=3/5 的
r_i−r_j−r_l≥−1 检查了可行性；参数化 D(h) 下 P0 实际只对 h≥WH=228/341 可行，
h=2/3 时缺 2/1023，故原“整条带 [2/3,HHI30] 已证”不成立。本脚本保留为历史
记录（40 项历史检查仍通过）；严格整条带覆盖由 `close/round18/piecewise_cover`
的分段固定先验（ε0=1/28，80 段）给出，反例见 `close/round18/audit_r12_route_c`。

复算链（全部只读复用 R5–R11；R12 新增部分见 local_gap_exact.py 与 probe_*.py）：
  1. R7 恒等式/引理复算；
  2. R9 三区间常数复算对账；
  3. 顺序侧 B&B 复算（1/32 主证书闭合；1/30、1/25 出 R6 轨道先验窗）；
  4. R11 轨道先验条带弱下界复用；
  5. 路线(c) 固定有理先验局部 gap 精确证书（不依赖 F_s≥ψ）；
  6. 路线(a) 更富先验族定位（数值，未达 ψ 如实记录）；
  7. 路线(b) primal 深剖分严格上界尝试（OPEN 如实记录）。

证明链：Fraction 区间算术 / Bernstein B&B / sympy 精确符号（Q(√105)）；
scipy/网格仅候选定位，不进证明链。退出码 0 表示复算链与已证结论一致。
"""
import os, sys, json, time
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
R9 = os.path.normpath(os.path.join(HERE, '..', '..', 'round9', 'kstar_struct'))
R11 = os.path.normpath(os.path.join(HERE, '..', '..', 'round11', 'kstar_struct'))
for p in (R7, R9, R11, os.path.join(ROOT, 'seq'), os.path.join(ROOT, 'static'), HERE):
    sys.path.insert(0, p)

import skeleton as sk  # noqa: E402
import tight_r9 as t9  # noqa: E402
import strip_orbit_exact as soe  # noqa: E402
import local_gap_exact as lg  # noqa: E402

HQ = sk.HQ
HI = sp.Rational(2, 3)
K1 = sp.simplify(-sp.diff(sk.G_SYM, sk.h).subs(sk.h, HQ))
PSI_HQ = sp.simplify(2 * HQ - 1 + HQ ** 2 * (1 - 2 * HQ) / 3 + sp.Rational(2, 81))
M0 = sp.simplify(PSI_HQ - sp.Rational(1, 27))
GPRIME = lambda x: sp.simplify(-2 * x ** 2 + 2 * x / 3 + 2)

results = {}
checks = []
t0 = time.time()


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)


# ---------- 1. R7 复用 ----------
def section_R7():
    idc = sk.identity_checks()
    pw = sk.pointwise_identity_checks()
    lem = sk.lemma_M_le_h()
    for name in ('B_identity_psi_minus_Phi', 'f_square_decomposition',
                 'D_orbit_eq_G', 'gprime_decreasing_on_[1/2,1]'):
        check(f"[已证] 复用 R7：{name}", bool(idc[name]))
    for name in ('A_M<=1/2_R0=0', 'k=1_R0=2r1-1', 'k=2_R0=2r2-1', 'k=3_R0=2r3-1'):
        check(f"[已证] 复用 R7：逐点恒等式 E_6=Φ+D · {name}", pw[name])
    check("[已证] 复用 R7：引理 M≤h", lem['algebra_identity'] == '0')
    return dict(identity=idc, pointwise=pw, lemma=lem)


# ---------- 2. R9 对账 ----------
def section_R9():
    rec = json.load(open(os.path.join(R9, 'check_r9_tight.json'), encoding='utf-8'))
    out = {}
    for key, case in rec['cases'].items():
        cfg = case['case']
        eps = F(cfg['eps0']); hmax = F(cfg['hmax'])
        tLM = F(cfg['target_LM']); tLu = F(cfg['target_Luv'])
        b = t9.feasible_bounds(hmax, target_DU=F(1, 10), target_LM=tLM, target_Luv=tLu)
        recorded = case['bnb']
        ok = (b['D_upper'] == recorded['D_upper'] and b['L_M'] == recorded['L_M'] and
              b['L_uv'] == recorded['L_uv'] and b['D_closed'] == recorded['D_closed'] and
              b['L_M_closed'] == recorded['L_M_closed'] and
              b['L_uv_closed'] == recorded['L_uv_closed'])
        check(f"[已证] R9 复算对账 {key}", ok,
              f"D_U={b['D_upper']} L_M={b['L_M']} L_uv={b['L_uv']}")
        out[key] = dict(match=bool(ok), chain_covered=case['chain_covered'])
    return out


# ---------- 3. 顺序侧 B&B ----------
CASES = [
    dict(key='eps0_1/32', eps0=F(1, 32), hmax=F(3333, 5000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=True, chain=True),
    dict(key='eps0_1/30', eps0=F(1, 30), hmax=F(669, 1000),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
    dict(key='eps0_1/25', eps0=F(1, 25), hmax=F(169, 250),
         target_LM=F(57, 100), target_Luv=F(27, 100), primary=False, chain=False),
]


def evaluate_case(case):
    eps = case['eps0']; hmax = case['hmax']
    b = t9.feasible_bounds(hmax, target_DU=F(1, 10),
                            target_LM=case['target_LM'], target_Luv=case['target_Luv'])
    Luv = F(b['L_uv']); LM = F(b['L_M']); DU = F(b['D_upper'])
    alpha = sp.simplify(K1 / (9 * Luv ** 2))
    cpr = sp.simplify(K1 ** 2 / (18 * Luv ** 2))
    margin_A = sp.simplify(M0 - alpha * eps * DU)
    margin_B = sp.simplify(GPRIME(hmax) - alpha * eps * LM)
    wmax = sp.simplify(alpha * eps)
    return dict(
        hmax=str(hmax), eps0=str(eps),
        D_U=str(DU), D_closed=bool(b['D_closed']), D_boxes=b['D_boxes'],
        L_M=str(LM), L_M_closed=bool(b['L_M_closed']), L_M_boxes=b['L_M_boxes'],
        L_uv=str(Luv), L_uv_closed=bool(b['L_uv_closed']), L_uv_boxes=b['L_uv_boxes'],
        alpha_f=float(alpha), c_proof=float(cpr),
        margin_A=float(margin_A), margin_B=float(margin_B), w_max=float(wmax),
        margin_A_pos=bool(margin_A.is_positive), margin_B_pos=bool(margin_B.is_positive),
        w_lt_1=bool(wmax < 1), cpr_gt_1_10=bool(sp.simplify(cpr - sp.Rational(1, 10)).is_positive))


def section_seq():
    out = {}
    for case in CASES:
        print(f"\n-- ε0={case['key']} hmax={case['hmax']} --", flush=True)
        cov = bool(sp.simplify(HQ + case['eps0'] - HI) < 0)
        if case['chain']:
            check("[已证] h_q+ε0 < 2/3（R6 静态先验窗覆盖）", cov)
        else:
            check("[未闭合] h_q+ε0 ≥ 2/3（先验窗不覆盖，B&B 界不进结论链）", not cov)
        rec = evaluate_case(case)
        check("[已证] B&B 闭合：D_U^*", rec['D_closed'], f"D_U^*={rec['D_U']}")
        check("[已证] B&B 闭合：L_M^*", rec['L_M_closed'], f"L_M^*={rec['L_M']}")
        check("[已证] B&B 闭合：L_uv^*", rec['L_uv_closed'], f"L_uv^*={rec['L_uv']}")
        check("[已证] c_proof=κ1²/(18 L_uv²)>0", rec['c_proof'] > 0,
              f"α*={rec['alpha_f']:.6f} c_proof={rec['c_proof']:.6f}")
        if case['primary']:
            check("[已证] 主证书 c_proof ≥ 0.1", rec['cpr_gt_1_10'],
                  f"c_proof={rec['c_proof']:.6f}")
        check("[已证] chamber A 余量 m0−αε0D_U>0", rec['margin_A_pos'],
              f"margin_A={rec['margin_A']:.6f}")
        check("[已证] chamber B 系数 g'(hmax)−αε0L_M>0", rec['margin_B_pos'],
              f"margin_B={rec['margin_B']:.6f}")
        check("[已证] w=αΔ≤αε0<1", rec['w_lt_1'], f"w_max={rec['w_max']:.4e}")
        out[case['key']] = dict(rec=rec, chain_covered=bool(case['chain'] and cov))
    return out


# ---------- 4. R11 轨道先验条带复用 ----------
def section_strip():
    strip = soe.analyze()
    wb = soe.weak_bound(strip['rows'])
    print(f"条带 [{strip['strip_lo']}, {strip['strip_hi']}]；"
          f"负多项式 {strip['n_negative']}/960", flush=True)
    return dict(strip=strip, weak=wb)


def main():
    print("== 1. 复用 R7 ==")
    r7 = section_R7()
    print("\n== 2. R9 对账 ==")
    r9 = section_R9()
    print("\n== 3. 顺序侧 B&B ==")
    seq = section_seq()
    print("\n== 4. R11 轨道先验条带复用 ==")
    strip = section_strip()

    # ---------- 5. 路线(c) 固定有理先验局部 gap 精确证书 ----------
    print("\n== 5. 路线(c) 局部 gap 精确证书 ==")
    res = lg.analyze()
    mono = res['monotonicity']
    checks_c = [res['prior']['feasible'], res['margin_HHI_pos'], res['margin_HI_pos'],
                mono['q_pp_neg'], mono['qp_HHI_pos'], mono['qp_HI_pos']]
    checks_c += [row['gap_positive'] for row in res['rows']]
    check("[历史记录：R18 更正其整条带覆盖缺口] 路线(c) P0 floor=3/5 局部 gap",
          all(checks_c),
          f"L/c={res['prior']['Lc_f']:.6f}；floor=3/5 可行={res['prior']['feasible']}；"
          f"h=2/3 可行={res['prior'].get('feasible_at_h_2_3')}（R18：缺 2/1023）；"
          f"旧最劣右端 HHI gap≥{res['worst']['gap_f']:.3e}")
    route_c = res

    # ---------- 6. 路线(a) 先验族定位（数值） ----------
    print("\n== 6. 路线(a) 先验族定位 ==")
    fam = {}
    try:
        fp = json.load(open(os.path.join(HERE, 'probe_local_gap.json'), encoding='utf-8'))
        psi_hhi = fp['psi_HHI']
        for key in ('orbit', 'two_orbit', 'f2_orbit', 'f3_diag'):
            if key in fp:
                fam[key] = dict(Lc_f=fp[key]['Lc_f'], margin_q=fp[key]['margin_f'],
                                diff_psi=fp[key]['Lc_f'] - psi_hhi)
        best_a = max(v['Lc_f'] for v in fam.values())
        check("[未闭合] 路线(a) 先验族未达 ψ", best_a < psi_hhi,
              f"HHI ψ={psi_hhi:.6f}；族最优 L/c={best_a:.6f}（差 ψ {best_a-psi_hhi:+.2e}）")
    except Exception as e:
        check("[未闭合] 路线(a) 先验族定位", False, f"探针结果缺失: {e}")

    # ---------- 7. 路线(b) primal 严格上界 ----------
    print("\n== 7. 路线(b) primal 严格上界 ==")
    route_b = None
    try:
        pp = json.load(open(os.path.join(HERE, 'probe_primal_r12.json'), encoding='utf-8'))
        route_b = pp
        closed_b = any(r['bnb_closed'] for r in pp['rows'])
        detail = '; '.join(f"h={r['h_f']:.4f} sup/c={r['grid_sup_c']:.4f} ψ={r['psi']:.4f} "
                          f"beats={r['beats_psi_grid']} closed={r['bnb_closed']}" for r in pp['rows'])
        check("[未闭合] 路线(b) primal 严格上界", not closed_b, detail)
    except Exception as e:
        check("[未闭合] 路线(b) primal 严格上界", False, f"探针结果缺失: {e}")

    results.update(dict(
        R7=r7, R9=r9, seq=seq, strip=strip, route_c=route_c, route_a=fam,
        route_b=route_b, elapsed_sec=round(time.time() - t0, 3),
        n_checks=len(checks),
        all_pass=all(ok for _, ok, _ in checks)))
    json.dump(results, open(os.path.join(HERE, 'check_r12_tight.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False, default=str)
    print(f"\n入口耗时 {results['elapsed_sec']}s；检查 {len(checks)} 条；"
          f"{'ALL PASS' if results['all_pass'] else 'HAS FAIL'}", flush=True)


if __name__ == '__main__':
    main()
