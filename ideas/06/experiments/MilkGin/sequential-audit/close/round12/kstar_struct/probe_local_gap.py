# -*- coding: utf-8 -*-
"""R12 路线(c) 探针：不依赖静态 ψ 下界的局部 gap 合并（固定有理先验 + 顺序侧上界）。

口径：
  顺序侧（R11 已证，复用）：chamber B  ψ−R_w ≥ c_proof·Δ²+(4/9)αΔ³ ≥ c_proof·Δ²，
  Δ=h−h_q，c_proof=18350080/166999563；chamber A 余量为常数 0.2199+，更宽。
  静态侧（固定有理先验 λ）：F_s ≥ L_λ/c（lower_bound_exact 精确枚举 960 策略）。
  ⟹ gap_F ≥ L_λ/c − q(h)，q(h)=ψ(h)−c_proof·(h−h_q)²。

本脚本（[数值] 定位候选 + [已证] Fraction 复核）：
  1. 复用 R11 JSON 记录的 6 支撑先验；
  2. 单轨道 (h,t,t) 三排列族、双轨道族扫描 t/w，Nelder–Mead 定位；
  3. 落点用 lower_bound_exact 精确复核，与 q(HHI) 在 Q(√105) 比较符号。
scipy/网格仅定位候选；证明链只用 Fraction/sympy 精确算术。
"""
import os, sys, json
from fractions import Fraction as F
import sympy as sp
import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
R11 = os.path.normpath(os.path.join(HERE, '..', '..', 'round11', 'kstar_struct'))
ROOT = os.path.normpath(os.path.join(HERE, '..', '..', '..'))
sys.path.insert(0, os.path.join(ROOT, 'static'))
import certify_static as cs  # noqa: E402

HQ = sp.simplify((5 + sp.sqrt(105)) / 24)
HI = sp.Rational(2, 3)
HHI = sp.simplify(HQ + sp.Rational(1, 30))
CPR = sp.Rational(18350080, 166999563)
C5 = F(1, 5)
h = sp.Symbol('h')
PSI = 2 * h - 1 + h ** 2 * (1 - 2 * h) / 3 + sp.Rational(2, 81)
QEXPR = sp.simplify(PSI - CPR * (h - HQ) ** 2)
Q_HHI = sp.simplify(QEXPR.subs(h, HHI))
Q_HI = sp.simplify(QEXPR.subs(h, HI))
print(f"条带 [{float(HI):.6f}, {float(HHI):.6f}]  q(2/3)={float(Q_HI):.6f} "
      f"q(HHI)={float(Q_HHI):.6f}")

# q'(h) 在条带内符号：无内部临界点（根在 -0.929, 1.152），故 q 单调增，max=q(HHI)
QP = sp.diff(QEXPR, h)
crit = [c for c in sp.solve(QP, h) if sp.im(c) == 0]
print(f"q' 实根: {[float(c) for c in crit]}（条带内无临界 ⟹ q 单调增）")


def eval_prior(worlds, wts):
    """返回 (L/c, L, info, feasible)。worlds/wts 为 Fraction。"""
    feas = all(cs.feasible_world([float(x) for x in r]) for r in worlds)
    L, info = cs.lower_bound_exact(worlds, wts)
    return L / C5, L, info, feas


def load_r11_priors():
    rec = json.load(open(os.path.join(R11, 'probe_family_exact.json'), encoding='utf-8'))
    out = []
    for r in rec:
        worlds = [[F(x) for x in w] for w in r['worlds']]
        wts = [F(x) for x in r['weights']]
        Lc, L, info, feas = eval_prior(worlds, wts)
        out.append(dict(tag=f"R11-LP@{r['h']}", worlds=worlds, wts=wts,
                        Lc=Lc, L=L, info=info, feasible=feas,
                        psi=float(sp.sympify(r['psi'])), diff=float(sp.sympify(r['diff']))))
    return out


def orbit_worlds(hh, t):
    """单轨道 (hh,t,t) 三排列各权 1/3。"""
    A = [(hh, t, t), (t, hh, t), (t, t, hh)]
    return A, [F(1, 3)] * 3


def two_orbit_worlds(hh, t, w):
    A = [(hh, t, t), (t, hh, t), (t, t, hh)]
    B = [(hh, F(1, 3), F(1, 3)), (F(1, 3), hh, F(1, 3)), (F(1, 3), F(1, 3), hh)]
    return A + B, [w / 3] * 3 + [(1 - w) / 3] * 3


def neg_orbit(x, hh):
    t, = x
    if not (0 <= t <= 1):
        return 1e9
    worlds, wts = orbit_worlds(F(hh), F(t).limit_denominator(1000))
    if not all(cs.feasible_world([float(y) for y in r]) for r in worlds):
        return 1e9
    Lc, _, _, _ = eval_prior(worlds, wts)
    return -float(Lc)


def neg_two_orbit(x, hh):
    t, w = x
    if not (0 <= t <= 1 and 0 <= w <= 1):
        return 1e9
    worlds, wts = two_orbit_worlds(F(hh), F(t).limit_denominator(1000), F(w).limit_denominator(1000))
    if not all(cs.feasible_world([float(y) for y in r]) for r in worlds):
        return 1e9
    Lc, _, _, _ = eval_prior(worlds, wts)
    return -float(Lc)


def f2(x, hh):
    t, s = x
    if not (0 <= t <= 1 and 0 <= s <= 1):
        return 1e9
    wh = F(hh).limit_denominator(1000)
    ft, fs = F(t).limit_denominator(1000), F(s).limit_denominator(1000)
    worlds = [(wh, ft, fs), (fs, wh, ft), (ft, fs, wh)]
    if not all(cs.feasible_world([float(y) for y in r]) for r in worlds):
        return 1e9
    Lc, _, _, _ = eval_prior(worlds, [F(1, 3)] * 3)
    return -float(Lc)


def f3(x, hh):
    t, q, w = x
    if not (0 <= t <= 1 and 0 <= q <= 1 and 0 <= w <= 1):
        return 1e9
    wh = F(hh).limit_denominator(1000)
    ft, fq = F(t).limit_denominator(1000), F(q).limit_denominator(1000)
    worlds = [(wh, ft, ft), (ft, wh, ft), (ft, ft, wh), (fq, fq, fq)]
    wts = [F(w) / 3] * 3 + [F(1 - w)]
    if not all(cs.feasible_world([float(y) for y in r]) for r in worlds):
        return 1e9
    Lc, _, _, _ = eval_prior(worlds, wts)
    return -float(Lc)


def optimize(fn, hh, seeds):
    best = None
    for seed in seeds:
        rr = minimize(fn, x0=seed, args=(hh,), method='Nelder-Mead',
                      options=dict(xatol=1e-7, fatol=1e-9, maxiter=300))
        if best is None or rr.fun < best.fun:
            best = rr
    return best.x


def main():
    rows = load_r11_priors()
    print("\n== R11 记录先验复核（精确枚举） ==")
    for r in rows:
        margin = sp.simplify(r['Lc'] - Q_HHI)
        print(f"  {r['tag']}: L/c={float(r['Lc']):.6f} q(HHI)={float(Q_HHI):.6f} "
              f"L−q={float(margin):+.6e} feasible={r['feasible']} 最优={r['info']}")

    # 单轨道族连续优化（数值定位）
    hh = float(HHI)
    best = None
    for seed in [0.32, 1 / 3, 0.335, 0.31]:
        rr = minimize(lambda x: neg_orbit(x, hh), x0=[seed], method='Nelder-Mead',
                      options=dict(xatol=1e-7, fatol=1e-9, maxiter=200))
        if best is None or rr.fun < best.fun:
            best = rr
    t = best.x[0]
    worlds, wts = orbit_worlds(F(hh).limit_denominator(1000), F(t).limit_denominator(1000))
    Lc, L, info, feas = eval_prior(worlds, wts)
    margin = sp.simplify(Lc - Q_HHI)
    print(f"\n== 单轨道族 (hh,t,t) 优化 ==")
    print(f"  hh={hh:.6f} t*={t:.5f} 精确 L/c={float(Lc):.6f} L−q={float(margin):+.6e} "
          f"feasible={feas} 最优={info}")

    # 双轨道族连续优化（数值定位）
    best2 = None
    for seed in [(0.328, 1.0), (1 / 3, 0.5), (0.335, 0.2), (0.31, 0.8)]:
        rr = minimize(lambda x: neg_two_orbit(x, hh), x0=seed, method='Nelder-Mead',
                      options=dict(xatol=1e-7, fatol=1e-9, maxiter=300))
        if best2 is None or rr.fun < best2.fun:
            best2 = rr
    t2, w2 = best2.x
    worlds2, wts2 = two_orbit_worlds(F(hh).limit_denominator(1000),
                                     F(t2).limit_denominator(1000), F(w2).limit_denominator(1000))
    Lc2, L2, info2, feas2 = eval_prior(worlds2, wts2)
    margin2 = sp.simplify(Lc2 - Q_HHI)
    print(f"\n== 双轨道族优化 ==")
    print(f"  t*={t2:.5f} w*={w2:.5f} 精确 L/c={float(Lc2):.6f} L−q={float(margin2):+.6e} "
          f"feasible={feas2} 最优={info2}")

    # F2 三参数轨道 (hh,t,s) 三排列
    x2 = optimize(f2, hh, [[1/3, 1/3], [0.328, 0.328], [0.33, 0.32]])
    ft2, fs2 = F(x2[0]).limit_denominator(1000), F(x2[1]).limit_denominator(1000)
    wh = F(hh).limit_denominator(1000)
    w2p = [(wh, ft2, fs2), (fs2, wh, ft2), (ft2, fs2, wh)]
    Lc_f2, L_f2, info_f2, feas_f2 = eval_prior(w2p, [F(1, 3)] * 3)
    margin_f2 = sp.simplify(Lc_f2 - Q_HHI)
    print(f"\n== F2 轨道 (hh,t,s) 优化 ==\n  t*={x2[0]:.5f} s*={x2[1]:.5f} "
          f"L/c={float(Lc_f2):.6f} L−q={float(margin_f2):+.6e}")

    # F3 轨道 + 对角世界
    x3 = optimize(f3, hh, [[0.328, 0.1, 1.0], [1/3, 0.03, 0.9], [0.33, 0.2, 0.8]])
    ft3, fq3, fw3 = (F(x3[0]).limit_denominator(1000), F(x3[1]).limit_denominator(1000),
                     F(x3[2]).limit_denominator(1000))
    w3p = [(wh, ft3, ft3), (ft3, wh, ft3), (ft3, ft3, wh), (fq3, fq3, fq3)]
    w3w = [fw3 / 3] * 3 + [F(1) - fw3]
    Lc_f3, L_f3, info_f3, feas_f3 = eval_prior(w3p, w3w)
    margin_f3 = sp.simplify(Lc_f3 - Q_HHI)
    print(f"\n== F3 轨道+对角 优化 ==\n  t*={x3[0]:.5f} q*={x3[1]:.5f} w*={x3[2]:.5f} "
          f"L/c={float(Lc_f3):.6f} L−q={float(margin_f3):+.6e}")

    psi_hhi = float(PSI.subs(h, HHI))
    out = dict(
        psi_HHI=psi_hhi,
        strip=dict(lo=str(HI), hi=str(HHI), hq=str(HQ)),
        c_proof=str(CPR), q_HHI=str(Q_HHI), q_HI=str(Q_HI),
        qmono_nocrit=all(float(c) < float(HI) or float(c) > float(HHI) for c in crit),
        r11_priors=[dict(tag=r['tag'], Lc=str(r['Lc']), Lc_f=float(r['Lc']),
                         margin_HHI=str(sp.simplify(r['Lc'] - Q_HHI)),
                         margin_f=float(r['Lc'] - Q_HHI), feasible=r['feasible'],
                         worlds=[[str(x) for x in w] for w in r['worlds']],
                         weights=[str(x) for x in r['wts']], info=[list(map(str, r['info'][0])),
                                                                  list(map(str, r['info'][1]))])
                    for r in rows],
        orbit=dict(t=float(t), worlds=[[str(x) for x in w] for w in worlds],
                   weights=[str(x) for x in wts], Lc=str(Lc), Lc_f=float(Lc),
                   margin_HHI=str(margin), margin_f=float(margin), feasible=feas,
                   info=[list(map(str, info[0])), list(map(str, info[1]))]),
        two_orbit=dict(t=float(t2), w=float(w2),
                       worlds=[[str(x) for x in w] for w in worlds2],
                       weights=[str(x) for x in wts2], Lc=str(Lc2), Lc_f=float(Lc2),
                       margin_HHI=str(margin2), margin_f=float(margin2), feasible=feas2,
                       info=[list(map(str, info2[0])), list(map(str, info2[1]))]),
        f2_orbit=dict(t=float(x2[0]), s=float(x2[1]),
                       worlds=[[str(x) for x in w] for w in w2p],
                       weights=[str(x) for x in [F(1, 3)] * 3],
                       Lc=str(Lc_f2), Lc_f=float(Lc_f2),
                       margin_HHI=str(margin_f2), margin_f=float(margin_f2), feasible=feas_f2,
                       info=[list(map(str, info_f2[0])), list(map(str, info_f2[1]))]),
        f3_diag=dict(t=float(x3[0]), q=float(x3[1]), w=float(x3[2]),
                     worlds=[[str(x) for x in w] for w in w3p],
                     weights=[str(x) for x in w3w], Lc=str(Lc_f3), Lc_f=float(Lc_f3),
                     margin_HHI=str(margin_f3), margin_f=float(margin_f3), feasible=feas_f3,
                     info=[list(map(str, info_f3[0])), list(map(str, info_f3[1]))]),
    )
    json.dump(out, open(os.path.join(HERE, 'probe_local_gap.json'), 'w', encoding='utf-8'),
              indent=1, ensure_ascii=False, default=str)
    return out


if __name__ == '__main__':
    main()
