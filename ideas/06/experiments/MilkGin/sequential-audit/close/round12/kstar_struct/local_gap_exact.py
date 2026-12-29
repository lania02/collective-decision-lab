# -*- coding: utf-8 -*-
"""R12 路线(c) 精确证书：不依赖静态 ψ 下界的局部 gap 合并（固定有理先验）。

R18 更正（2026-12-29）：本文件是 R12 历史记录。`feasible_world_exact` 只检查
固定 floor=3/5 的旧域 r_i−r_j−r_l≥−1（等价于 h=1 的 D(h)），并未检查参数化
D(h)= {r_i−r_j−r_l≥−h}。P0 实际只在 h≥WH=228/341 可行；h=2/3 时违反 2/1023。
因此旧证书只覆盖 [WH,HHI30]，不覆盖 [2/3,WH)。整条带修复与 ε0=1/28 证书见
`close/round18/audit_r12_route_c/` 与 `close/round18/piecewise_cover/`。

以下为原始 R12 文档（保留不改写历史）：

论证链（证明链全部 Fraction / sympy 精确算术；Q(√105) 内符号判定）：

  顺序侧（R11 已证，复用 R9 B&B 常数）：chamber B
      ψ(h) − R_w ≥ c_proof·Δ² + (4/9)αΔ³ ≥ c_proof·Δ²，  Δ=h−h_q；
  chamber A 余量 m0−αε0D_U>0（常数，更宽）。故 R_w ≤ ψ(h) − c_proof·Δ² = q(h)。
  静态侧（固定有理先验 λ0）：F_s ≥ L(λ0)/c，L 由 lower_bound_exact 枚举 960 策略。
  ⟹ gap_F = F_s − F_q ≥ L(λ0)/c − q(h)。

  q(h)=ψ(h)−c_proof·(h−h_q)² 在条带 [2/3, HHI] 单调增（q''<0，q'(HHI)>0），
  故最劣点为右端 HHI；只需 L(λ0)/c > q(HHI)（精确符号）。

口径：c=1/5；ψ(h)=2h−1+h²(1−2h)/3+2/81；c_proof=18350080/166999563。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
import certify_static as cs  # noqa: E402

HQ = sp.simplify((5 + sp.sqrt(105)) / 24)
HI = sp.Rational(2, 3)
HHI = sp.simplify(HQ + sp.Rational(1, 30))
D0 = sp.simplify(HI - HQ)
CPR = sp.Rational(18350080, 166999563)
C5 = F(1, 5)
h = sp.Symbol('h')
PSI = 2 * h - 1 + h ** 2 * (1 - 2 * h) / 3 + sp.Rational(2, 81)
QEXPR = sp.simplify(PSI - CPR * (h - HQ) ** 2)
QP = sp.diff(QEXPR, h)
QPP = sp.diff(QEXPR, h, 2)
Q_HHI = sp.simplify(QEXPR.subs(h, HHI))
Q_HI = sp.simplify(QEXPR.subs(h, HI))

# 固定有理先验 P0：单轨道 (wh, tt, tt) 三排列，各权 1/3（tt=303/923, wh=228/341）
WH = F(228, 341)
TT = F(303, 923)
P0_WORLDS = [(WH, TT, TT), (TT, WH, TT), (TT, TT, WH)]
P0_WEIGHTS = [F(1, 3), F(1, 3), F(1, 3)]


def feasible_world_exact(r):
    """旧口径 D：floor=3/5 ⟺ r_i−r_j−r_l ≥ −1（仅 h=1 的特例；非参数化 D(h)）。"""
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if sp.simplify(r[i] - r[j] - r[l] + 1) < 0:
            return False
    return all(F(0) <= x <= F(1) for x in r)


def feasible_world_at_h(r, h):
    """R18 审计用的参数化可行性：r∈[0,1]^3 且 r_i−r_j−r_l ≥ −h。"""
    if not all(F(0) <= x <= F(1) for x in r):
        return False
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if r[i] - r[j] - r[l] + h < 0:
            return False
    return True


def static_lower(worlds, weights):
    """lower_bound_exact 精确枚举，返回 (L 悔损单位, info)。"""
    return cs.lower_bound_exact([list(w) for w in worlds], list(weights))


RAD105 = sp.sqrt(105)
# √105 ∈ [102469/10000, 102470/10000]（有理数夹逼，平方核验：105 介于两端平方之间）
RAD_LO = F(102469, 10000)
RAD_HI = F(102470, 10000)
assert RAD_LO ** 2 < 105 < RAD_HI ** 2


def positive_in_Qsqrt105(expr):
    """Q(√105) 内符号判定：分解 a0+a1√105，用 √105 有理区间端点夹逼。

    返回 (ok, witness)。a1<0 时最小值在右端；a1>0 在左端；a1=0 直接判 a0。
    全程 Fraction 有理数算术，不依赖 sympy 浮点。
    """
    poly = sp.Poly(sp.expand(expr), RAD105)
    coeffs = poly.all_coeffs()
    a1 = F(coeffs[0].p, coeffs[0].q) if len(coeffs) == 2 else F(0)
    a0 = F(coeffs[-1].p, coeffs[-1].q)
    v_at_lo = a0 + a1 * RAD_LO
    v_at_hi = a0 + a1 * RAD_HI
    if a1 < 0:
        lower = v_at_hi  # 负系数：√105 取上界时值最小
    elif a1 > 0:
        lower = v_at_lo  # 正系数：√105 取下界时值最小
    else:
        lower = a0
    ok = lower > 0
    return bool(ok), dict(a0=str(a0), a1=str(a1), rad_lo=str(RAD_LO), rad_hi=str(RAD_HI),
                          val_at_lo=str(v_at_lo), val_at_hi=str(v_at_hi),
                          val_at_lo_f=float(v_at_lo), val_at_hi_f=float(v_at_hi),
                          lower=str(lower), lower_f=float(lower))


def monotonicity():
    """q(h) 单调增证明：q''<0 ⟹ q' 递减；q'(HHI)>0 ⟹ 条带内 q'>0。"""
    qpp_strip = sp.simplify(QPP.subs(h, HI))  # q'' 递减，最松在 HI
    qp_hhi = sp.simplify(QP.subs(h, HHI))
    qp_hi = sp.simplify(QP.subs(h, HI))
    return dict(
        q_pp=str(QPP), q_pp_at_HI=str(qpp_strip),
        q_pp_neg=bool(qpp_strip < 0),
        qp_at_HHI=str(qp_hhi), qp_HHI_pos=bool(qp_hhi > 0),
        qp_at_HI=str(qp_hi), qp_HI_pos=bool(qp_hi > 0),
        note="q''<0 于条带；q' 递减，最小值在 HHI；q'(HHI)>0 ⟹ q'>0 全条带，q 单调增。")


def analyze():
    feas = [feasible_world_exact(r) for r in P0_WORLDS]
    feas_start = [feasible_world_at_h(r, F(2, 3)) for r in P0_WORLDS]
    L, info = static_lower(P0_WORLDS, P0_WEIGHTS)
    Lc = L / C5
    margin_HHI = sp.simplify(Lc - Q_HHI)
    margin_HI = sp.simplify(Lc - Q_HI)
    ok_hhi, wit_hhi = positive_in_Qsqrt105(margin_HHI)
    ok_hi, wit_hi = positive_in_Qsqrt105(margin_HI)
    mono = monotonicity()
    # q' 符号也走 Q(√105) 区间夹逼
    ok_qp_hhi, wit_qp_hhi = positive_in_Qsqrt105(sp.simplify(QP.subs(h, HHI)))
    ok_qp_hi, wit_qp_hi = positive_in_Qsqrt105(sp.simplify(QP.subs(h, HI)))
    mono['qp_HHI_witness'] = wit_qp_hhi
    mono['qp_HI_witness'] = wit_qp_hi
    mono['qp_HHI_pos'] = ok_qp_hhi
    mono['qp_HI_pos'] = ok_qp_hi

    # 合并 gap 下界表（条带端点 + 候选有理点）
    pts = [HI, sp.Rational(667, 1000), HHI]
    rows = []
    for x in pts:
        qv = sp.simplify(QEXPR.subs(h, x))
        gap = sp.simplify(Lc - qv)
        ok_g, wit_g = positive_in_Qsqrt105(gap)
        rows.append(dict(h=str(x), h_f=float(x), q=str(qv), q_f=float(qv),
                         gap_lower=str(gap), gap_f=float(gap),
                         gap_positive=bool(ok_g), witness=wit_g))
    worst = min(rows, key=lambda r: r['gap_f'])
    return dict(
        prior=dict(
            worlds=[[str(x) for x in w] for w in P0_WORLDS],
            weights=[str(x) for x in P0_WEIGHTS],
            feasible=all(feas),
            feasible_legacy_floor_3_5=all(feas),
            feasible_at_h_2_3=all(feas_start),
            scope_warning=("历史口径：feasible 仅按 floor=3/5（h=1）检查；"
                           "P0 在 h=2/3 不可行（缺 2/1023），整条带覆盖已由 R18 分段证书取代"),
            L=str(L), Lc=str(Lc), Lc_f=float(Lc),
            info=[list(map(str, info[0])), list(map(str, info[1]))]),
        q=dict(expression=str(sp.expand(QEXPR)), Q_HHI=str(Q_HHI), Q_HI=str(Q_HI),
               Q_HHI_f=float(Q_HHI), Q_HI_f=float(Q_HI)),
        margin_HHI=str(margin_HHI), margin_HHI_f=float(margin_HHI),
        margin_HHI_pos=ok_hhi, margin_HHI_witness=wit_hhi,
        margin_HI=str(margin_HI), margin_HI_f=float(margin_HI),
        margin_HI_pos=ok_hi, margin_HI_witness=wit_hi,
        monotonicity=mono, rows=rows, worst=worst,
        conclusion=('固定有理先验 P0 下 F_s≥L/c；q(h) 条带单调增；最劣右端 HHI，'
                    'L/c−q(HHI)>0（精确符号）⟹ gap_F≥L/c−q(h)>0 于整条带，'
                    '未使用 F_s≥ψ(h) 静态下界。'))


if __name__ == '__main__':
    import json
    res = analyze()
    print(json.dumps(res, indent=1, ensure_ascii=False, default=str))
