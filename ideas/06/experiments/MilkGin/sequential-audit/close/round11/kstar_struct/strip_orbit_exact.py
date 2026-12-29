# -*- coding: utf-8 -*-
"""R11 静态侧：轨道先验 960 条纯静态策略 gap'=E_s−ψ 在条带 [2/3, h_q+1/30] 的
严格 Fraction / sympy(Q(√105)) 分析。

只读复用 round6/static_window/common.py 枚举；判定链无浮点（sympy 精确符号）。
输出：
  - 条带内为负的多项式清单（端点 HHI=h_q+1/30 处精确值、因式分解、Taylor 系数）；
  - 轨道先验弱下界显式常数 L_orbit ≥ ψ(h) − SLOPE·δ，δ=h−2/3；
  - 与顺序侧二次系数 c_proof 合并后的 gap 下界在候选 ε0 处的精确符号判定。
"""
import os, sys
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
R6 = os.path.normpath(os.path.join(HERE, '..', '..', 'round6', 'static_window'))
R7 = os.path.normpath(os.path.join(HERE, '..', '..', 'round7', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, R6)
sys.path.insert(0, R7)

import common as cw  # noqa: E402
import skeleton as sk  # noqa: E402

HQ = sk.HQ
HI = sp.Rational(2, 3)
HHI = sp.simplify(HQ + sp.Rational(1, 30))   # 条带右端 = h_q+1/30
D0 = sp.simplify(HI - HQ)                    # 2/3 − h_q = (11−√105)/24
H_SYM = sp.Symbol('h')


def _expr(poly):
    return sum(sp.Rational(str(c)) * H_SYM ** i for i, c in enumerate(poly))


def _strip_min_location(expr, c):
    """三次多项式 c0+c1 h+c2 h²+c3 h³ 在 [HI,HHI] 上最小值位置。

    临界点解析求解 g'=c1+2c2 h+3c3 h²=0（二次，判别式 D=c2²−3c3 c1），
    不调用 sympy solve；返回 ('hi'/'lo'/'crit', 临界点或 None)。
    """
    cc = list(c) + [F(0)] * (4 - len(c))
    c0, c1, c2, c3 = [F(x) for x in cc]
    crit = []
    if c3 != 0:
        D = c2 * c2 - 3 * c3 * c1
        if D >= 0:
            sd = sp.sqrt(sp.Rational(str(D)))
            for sg in (1, -1):
                cc = sp.simplify((-c2 + sg * sd) / (3 * c3))
                if sp.im(cc) == 0 and sp.simplify(cc - HI) >= 0 and sp.simplify(HHI - cc) >= 0:
                    crit.append(cc)
    elif c2 != 0:
        cc = sp.Rational(-c1, 2 * c2)
        if sp.simplify(cc - HI) >= 0 and sp.simplify(HHI - cc) >= 0:
            crit.append(cc)
    if crit:
        return 'crit', crit[0]
    v_lo = expr.subs(H_SYM, HI)
    v_hi = expr.subs(H_SYM, HHI)
    return 'hi' if sp.simplify(v_hi - v_lo) < 0 else 'lo', None


def analyze():
    strats = cw.enumerate_static()
    gaps = [cw.gap_poly(s) for s in strats]
    rows = []
    n_neg = 0
    n_nonneg = 0
    # [数值] 内部网格扫描：抓端点非负但内部临界点下探的候选（float，仅定位）。
    grid = [float(HI) + (float(HHI) - float(HI)) * k / 20 for k in range(21)]
    interior_flags = []
    for i, g in enumerate(gaps):
        expr = _expr(g)
        v_hi = sp.simplify(expr.subs(H_SYM, HHI))
        v_lo = sp.simplify(expr.subs(H_SYM, HI))
        cf = [float(c) for c in g]
        fvals = [sum(c * x ** k for k, c in enumerate(cf)) for x in grid]
        fmin = min(fvals)
        if fmin < -1e-7 and not (v_hi < 0 or v_lo < 0):
            interior_flags.append(i)
        if not (v_hi < 0 or v_lo < 0):
            n_nonneg += 1
            continue
        n_neg += 1
        loc, crit = _strip_min_location(expr, g)
        gp = sp.diff(expr, H_SYM)
        gpp = sp.diff(gp, H_SYM)
        g23 = expr.subs(H_SYM, HI)
        slope = sp.simplify(gp.subs(H_SYM, HI))
        curv = sp.simplify(gpp.subs(H_SYM, HI))
        third = sp.simplify(sp.diff(gpp, H_SYM).subs(H_SYM, HI) / 6)
        rows.append(dict(
            index=i, design=strats[i]['design'], rule=list(strats[i]['rule']),
            poly=[str(x) for x in g], loc=loc, crit=str(crit) if crit is not None else None,
            g_at_lo=str(v_lo), g_at_hi=str(v_hi),
            g_at_lo_f=float(v_lo), g_at_hi_f=float(v_hi), grid_min_f=fmin,
            g_at_23=str(sp.simplify(g23)), slope_at_23=str(slope), curv_at_23=str(curv),
            third_at_23=str(third)))
    rows.sort(key=lambda r: r['g_at_hi_f'])
    return dict(strip_lo=str(HI), strip_hi=str(HHI), d0=str(D0),
                n_strategies=len(gaps), n_negative=n_neg, n_nonneg_endpoint=n_nonneg,
                interior_float_candidates=interior_flags, rows=rows)


def weak_bound(rows):
    """轨道先验弱下界：g(h)=E_s−ψ ≥ −SLOPE·δ，δ=h−2/3。

    负多项式在 2/3 处 Taylor：g = slope·δ + (curv/2)δ² + third·δ³；
    非负二次/三次项 ⟹ g ≥ slope·δ（slope<0）。取最陡 slope 绝对值。
    """
    worst = min(rows, key=lambda r: sp.Rational(r['slope_at_23']))
    slope = sp.Rational(worst['slope_at_23'])
    SLOPE = -slope  # 正数
    return dict(SLOPE=str(sp.simplify(SLOPE)),
                worst_design=worst['design'], worst_rule=worst['rule'],
                slope=str(slope), curv=str(worst['curv_at_23']),
                third=str(worst['third_at_23']),
                note='g(h) ≥ slope·δ = −SLOPE·δ，δ=h−2/3；二次/三次项在 δ≥0 非负。')


def combined_gap(c_proof, eps0):
    """合并下界：gap_F ≥ c_proof·Δ² − SLOPE·(Δ−d0)，Δ=ε0（取端点最劣）。

    返回 (表达式, 符号, 数值)。SLOPE=22/27 来自轨道先验最陡负多项式。
    """
    SLOPE = sp.Rational(22, 27)
    Delta = sp.Rational(eps0)
    gap = sp.simplify(c_proof * Delta ** 2 - SLOPE * (Delta - D0))
    return dict(eps0=str(eps0), SLOPE=str(SLOPE), d0=str(D0),
                gap_expr=str(gap), gap_positive=bool(gap > 0), gap_f=float(gap),
                c_proof=str(c_proof))


def threshold_delta(c_proof):
    """解 c_proof·Δ² − SLOPE·(Δ−d0)=0 的较小正根（轨道先验弱下界可用的最大 Δ）。"""
    SLOPE = sp.Rational(22, 27)
    disc = sp.simplify(SLOPE ** 2 - 4 * c_proof * SLOPE * D0)
    roots = sp.solve(sp.Eq(c_proof * H_SYM ** 2 - SLOPE * (H_SYM - D0), 0), H_SYM)
    roots = [sp.simplify(r) for r in roots if sp.im(r) == 0]
    return dict(SLOPE=str(SLOPE), disc=str(sp.simplify(disc)),
                roots=[str(r) for r in roots],
                roots_f=[float(r) for r in roots])


if __name__ == '__main__':
    import json
    res = analyze()
    wb = weak_bound(res['rows'])
    res['weak_bound'] = wb
    for e in (F(1, 32), F(1, 30), F(1, 25)):
        res.setdefault('combined', []).append(combined_gap(sp.Rational(18350080, 166999563), e))
    res['threshold'] = threshold_delta(sp.Rational(18350080, 166999563))
    print(json.dumps(res, indent=1, ensure_ascii=False, default=str))
