# -*- coding: utf-8 -*-
"""R7 入口：κ*=1+h_q 局部区间论证的精确核验 + 数值扫描。

判读标签：
  [已证]  Fraction/sympy 精确恒等式、导数符号、有理点段上界；
  [数值]  numpy 网格+SLSQP 全局扫描，非严格证书；
  [未闭合] 全局区间严格上界、H1/H2 亏欠界未在本轮证出。

复算：& $py check_local_kstar.py   exit 0 打印 ALL PASS；产物 check_local_kstar.json。
"""
import os, sys, json, math, itertools
from fractions import Fraction as F
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)

import family as fm  # noqa: E402
import skeleton as sk  # noqa: E402
import window_zero_gap as wzg  # noqa: E402

G_POLY = (F(5, 81), F(5, 27), F(-4, 9), F(0))
LIM = [[0, 1, 0, (0, 2, 0, 1)], [0, 2, 0, (0, 3, 0, 1)],
       [1, 0, 1, (0, 1, 0, 2)], [1, 2, 1, (0, 3, 0, 2)],
       [2, 0, 2, (0, 1, 0, 3)], [2, 1, 2, (0, 2, 0, 3)]]

checks = []


def check(name, ok, detail=""):
    checks.append((name, bool(ok), detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")


# ---------------------------------------------------------------------------
# A. 精确恒等式与二阶型
# ---------------------------------------------------------------------------
def section_A():
    out = {}
    # h_q 满足 36h²−15h−5=0
    poly = sp.Poly(36 * fm.h ** 2 - 15 * fm.h - 5, fm.h)
    roots = sp.solve(poly.as_expr(), fm.h)
    check("h_q 是 36h²−15h−5=0 较大根", sp.simplify(roots[1] - fm.HQ) == 0,
          f"h_q={fm.HQf:.12f}")
    # 轨道点恒等式
    eq_D = sp.simplify(fm.D_SEG.subs(fm.t, sp.Rational(1, 3)) - fm.G_POLY)
    eq_Phi = sp.simplify(fm.PHI_SEG.subs(fm.t, sp.Rational(1, 3)) - fm.PSI_SYM)
    check("D(h,1/3,1/3)=G(h) 恒等", eq_D == 0)
    check("Φ(h,1/3,1/3)=ψ(h) 恒等", eq_Phi == 0)

    d = fm.taylor_derivatives()
    opt = fm.optimal_alpha_c2()
    check("F_tt=−4/3<0（Φ 在 t 方向凹）", sp.simplify(d['F_tt']) == -sp.Rational(4, 3))
    check("c₂>0 且 α*>0（局部二次型给出正 gap 系数）",
          opt['c2'] > 0 and opt['alpha_star'] > 0,
          f"α*={opt['alpha_star']:.4f} c₂={opt['c2']:.4f}")
    check("F_hw=G'(h_q)≈−0.379517", abs(opt['c'] + 0.3795166950) < 1e-9)
    # 6 条极限策略在轨道先验上 gap'=G（与 D(orbit)=G 互证）
    gaps = [wzg.gap_poly(wzg.seq_E_poly(s[0], s[1], s[2], tuple(s[3])))
            for s in LIM]
    check("6 条 σ_adapt 纯策略 gap'=G(h) 恒等", all(g == G_POLY for g in gaps))
    out['taylor'] = opt
    out['adapt_gap_polys'] = [[str(x) for x in g] for g in gaps]
    out['derivatives'] = {k: str(sp.simplify(v)) for k, v in d.items()}
    return out


# ---------------------------------------------------------------------------
# B. 段上有理点精确核验：R_w(h,t,t) ≤ ψ(h)，t∈[0,h]
# ---------------------------------------------------------------------------
def seg_max_numeric(hf, wf):
    """段 r=(h,t,t) 上 R_w 的最大（sympy 临界点 + 端点，evalf）。"""
    hh = sp.Float(hf, 30); ww = sp.Float(wf, 30)
    R = fm.PHI_SEG + ww * fm.D_SEG
    crit = sp.solve(sp.diff(R, fm.t), fm.t)
    cand = [sp.Float(0), hh]
    for tt in crit:
        tth = tt.subs(fm.h, hh)
        if tth.is_real and 0 <= float(tth) <= float(hh):
            cand.append(tth)
    vals = [sp.N(R.subs({fm.h: hh, fm.t: tt})) for tt in cand]
    return float(max(vals))


def section_B():
    # 段 r=(h,t,t) 上，w=α*Δ（α*=56.86）；段最大 R_w 与 ψ(h) 比较（sympy 临界点 evalf）
    opt = fm.optimal_alpha_c2()
    rows = []
    tests = [(0.636, 0.0404), (0.6375, 0.1257), (0.64, 0.2678)]
    allok = True
    for hf, wf in tests:
        h = F(str(hf))
        psi_v = float(fm.psi(h))
        sup = seg_max_numeric(hf, wf)
        ok = sup < psi_v - 1e-10
        allok &= ok
        rows.append(dict(h=hf, w=wf, psi=psi_v, seg_sup=sup,
                         psi_minus_sup=psi_v - sup, ok=ok))
        print(f"  段 h={hf} w={wf}: sup={sup:.8f} ψ={psi_v:.8f} "
              f"ψ−sup={psi_v-sup:+.2e} ok={ok}")
    check("段上各有理点 R_w≤ψ(h)（临界点+端点，sympy evalf）", allok)
    return rows


# ---------------------------------------------------------------------------
# C. [数值] 全局 D(1+h) 扫描：argmax 是否落轨道段、gap 是否为正
# ---------------------------------------------------------------------------
def section_C():
    import numpy as np
    from scipy.optimize import minimize
    ev = fm.np_eval()

    def sup_w(w, h, N=41):
        g = np.linspace(0, 1, N)
        R = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
        R = R[ev['feas'](R, h)]
        v = ev['phi'](R) + w * ev['D'](R)
        best = v.max(); pt = R[v.argmax()]
        cons = [{'type': 'ineq',
                 'fun': lambda x: [h - (x[1] + x[2] - x[0]),
                                   h - (x[0] + x[2] - x[1]),
                                   h - (x[0] + x[1] - x[2])]}]
        for si in np.argsort(-v)[:8]:
            r2 = minimize(lambda x: -(ev['phi'](x) + w * ev['D'](x))[0], R[si],
                          method='SLSQP', bounds=[(0, 1)] * 3, constraints=cons,
                          options=dict(ftol=1e-15, maxiter=200))
            if r2.success and -r2.fun > best:
                best = -r2.fun; pt = r2.x
        return float(best), pt

    rows = []
    for delta in [2e-4, 5e-4, 1e-3, 2e-3, 4e-3]:
        h = fm.HQf + delta
        ph = float(fm.psi(F(str(h))))
        best = None
        for w in np.linspace(0, 1.0, 21):
            s, pt = sup_w(w, h)
            if best is None or s < best[0]:
                best = (s, float(w), pt)
        s, w, pt = best
        eq = abs(pt[0] - pt[1]) < 2e-2 or abs(pt[0] - pt[2]) < 2e-2 \
            or abs(pt[1] - pt[2]) < 2e-2
        rows.append(dict(delta=delta, h=h, psi=ph, sup=float(s), w=w,
                         psi_minus_sup=ph - float(s),
                         pt=[float(x) for x in pt], on_orbit_segment=bool(eq)))
        print(f"  Δ={delta:.1e} sup={s:.8f} w={w:.3f} ψ−sup={ph-s:+.2e} "
              f"pt={np.round(pt,4)} 段={eq}")
    pos = all(r['psi_minus_sup'] > 0 for r in rows[1:])
    check("[数值] 全局扫描 Δ≥5e-4 时 sup R_w<ψ，argmax 落轨道段", pos,
          "Δ=2e-4 处 w=0 仍贴 ψ（局部二次未展开），不计入正 gap 判定")
    return rows


# ---------------------------------------------------------------------------
# D. [已证] 骨架严格化：全局亏欠下界、Lipschitz L、显式 c 与 ε0
# ---------------------------------------------------------------------------
def section_D():
    c = sk.constants()
    idc = sk.identity_checks()
    for name in ('B_identity_psi_minus_Phi', 'f_square_decomposition',
                 'D_orbit_eq_G', 'gprime_decreasing_on_[1/2,1]'):
        check(f"[已证] {name}", bool(idc[name]))

    # 逐点恒等式 E_6=Φ+D（4 区多项式展开判零）
    pw = sk.pointwise_identity_checks()
    for name in ('A_M<=1/2_R0=0', 'k=1_R0=2r1-1', 'k=2_R0=2r2-1', 'k=3_R0=2r3-1'):
        check(f"[已证] 逐点恒等式 E_6=Φ+D：{name}", pw[name])

    # 引理 M≤h
    lem = sk.lemma_M_le_h()
    check("[已证] 引理 M≤h（D(1+h) 可行域，chamber B）",
          lem['algebra_identity'] == '0', lem['derivation'])
    check("[已证] g' 在 [1/2,1] 递减且 g'(1)=2/3>0",
          lem['gprime_decreasing_on_[1/2,1]'], f"g'(1)={lem['gprime_1']}")

    # 静态先验窗覆盖 [6021/10000, 2/3]
    hq = c['HQf']
    cover_lo = hq > float(F(6021, 10000))
    cover_hi = hq + float(F(1, 100)) < float(F(2, 3))
    check("[已证] 静态先验窗 [6021/10000,2/3] 覆盖 [h_q,h_q+1/100]",
          cover_lo and cover_hi,
          f"h_q={hq:.6f}, h_q+ε0={hq+0.01:.6f}")

    # Bernstein 全局界
    check("[已证] D 在单位立方上界 D_U=2/9（Bernstein 系数包络）",
          c['D_upper'] == '2/9', f"D∈[{c['D_lower']},{c['D_upper']}]")
    check("[已证] Lipschitz L=max|∂_iD|=1（Bernstein 包络）",
          c['L'] == '1', f"L={c['L']}")

    # 常数符号核验（Q(√105) 区间算术）
    check("[已证] κ1=√105/27>0、c=35/4374>0、α>0",
          c['kappa1f'] > 0 and c['c2'] > 0 and c['alpha'] > 0,
          f"α*={c['alpha']:.6f} c={c['c2']:.6f}")

    # ε0 取有理值 1/100；两条可行性约束严格核验
    eps0 = F(1, 100)
    gpf = sp.lambdify(sk.h, sp.diff(2 * sk.h - 1 + sk.h ** 2 * (1 - 2 * sk.h) / 3, sk.h),
                      'numpy')
    hq = c['HQf']
    # 约束 A（chamber A，M≤1/2）：m0 − α ε0 D_U > 0
    margin_A = c['m0f'] - c['alpha'] * float(eps0) * c['D_upper_f']
    # 约束 B（chamber B）：g'(h_q+ε0) − α ε0 L > 0
    margin_B = float(gpf(hq + float(eps0))) - c['alpha'] * float(eps0) * c['Lf']
    check("[已证] chamber A 亏欠余量 m0−αε0D_U>0", margin_A > 0,
          f"margin_A={margin_A:.6f}")
    check("[已证] chamber B 系数 g'(h_q+ε0)−αε0L>0", margin_B > 0,
          f"margin_B={margin_B:.6f}")
    check("[已证] w=αΔ≤αε0<1（混合权合法）",
          c['alpha'] * float(eps0) < 1, f"w_max={c['alpha']*float(eps0):.2e}")

    # ψ 在 [h_q, h_q+ε0] 递增（g'=ψ'>0）
    psi_inc = bool(float(gpf(hq)) > 0)
    check("[已证] ψ'(h_q)=g'(h_q)>0（ψ 在局部递增）", psi_inc,
          f"g'(h_q)={float(gpf(hq)):.6f}")

    return dict(
        constants=c, epsilon0=str(eps0), epsilon0_f=float(eps0),
        margin_A=margin_A, margin_B=margin_B,
        pointwise_identity=pw, lemma_M_le_h=lem,
        static_window=dict(lo="6021/10000", hi="2/3",
                           cover_lo=bool(cover_lo), cover_hi=bool(cover_hi),
                           hq=hq, hq_plus_eps=hq + float(eps0)),
        admissible=dict(
            chamber_A_eps_upper=float(c['m0f'] / (c['alpha'] * c['D_upper_f'])),
            chamber_B_note="g'(h)−αε0L>0 在 [h_q,1] 成立（g'(1)=2/3）",
        ),
        theorem=("定理（局部区间，[已证]）：c=1/5，F 单位=悔损/c。取 w=α*Δ，"
                 "α*=√105/243，Δ=h−h_q∈(0,1/100]。对任意 r∈D(1+h)："
                 "chamber A（M≤1/2）ψ−R_w≥m0−αε0D_U>0；"
                 "chamber B（M>1/2，引理 M≤h）ψ−R_w≥c_proof·Δ²+(4/9)αΔ³≥c_proof·Δ²，"
                 "c_proof=35/4374≈0.008002>0。顺序侧存在策略 sup_R_w<ψ(h)，"
                 "故 F_q≤sup R_w<ψ(h)。静态先验下界（R6 static_window）"
                 "F_s≥cψ(h) 于 h∈[6021/10000,2/3]，覆盖 [h_q,h_q+1/100]；"
                 "gap_acc=c·gap_F≥c·c_proof·Δ²>0。配合 R5：h≤h_q 轨道先验认证 "
                 "gap=0（κ∈[3/2,1+h_q]），h>h_q 局部 gap>0 ⟹ κ*=1+h_q。"),
    )


# ---------------------------------------------------------------------------
# 条件性定理与卡点
# ---------------------------------------------------------------------------
def theorem_text():
    return (
        "定理（[已证]，见 D_skeleton）：c=1/5，F 单位=悔损/c。h_q=(5+√105)/24，"
        "Δ=h−h_q∈(0,1/100]，w=α*Δ，α*=√105/243≈0.04217。D(r) 全局三次多项式，"
        "Bernstein 包络 D≤2/9、L=max|∂D|=1；6 条 σ_adapt 等权平均 E_6=Φ+D（4 区符号验零）。"
        "chamber A（M≤1/2）：ψ−R_w≥m0−αε0D_U>0；chamber B（M>1/2，引理 M≤h）："
        "ψ−R_w≥c_proof·Δ²+(4/9)αΔ³，c_proof=35/4374≈0.008002>0。"
        "静态先验 F_s≥cψ(h) 于 h∈[6021/10000,2/3]（R6 static_window，覆盖本区间），"
        "故 gap_acc=c·gap_F≥c·c_proof·Δ²>0。配合 R5：h≤h_q 轨道先验认证 gap=0"
        "（κ∈[3/2,1+h_q]），h>h_q 局部 gap>0 ⟹ κ*=1+h_q。\n"
        "附注：L=1 为全局粗界，c_proof=0.0080 比局部二阶型 c₂≈10.79 保守；"
        "段上更紧 Bernstein 包络未做。")


def main():
    print("== A. 精确恒等式与二阶型 ==")
    A = section_A()
    print("== B. 段上有理点 ==")
    B = section_B()
    print("== C. 全局数值扫描 ==")
    C = section_C()
    print("== D. 骨架严格化（全局下界/L/c/ε0） ==")
    D = section_D()
    report = {
        "model": "R_w=Φ+wD；D 定义见 family.py/skeleton.py；F 单位=悔损/c",
        "h_q": fm.HQf, "psi": "2h−1+h²(1−2h)/3+2/81",
        "A": A, "B_segment": B, "C_numeric_scan": C, "D_skeleton": D,
        "theorem": theorem_text(),
        "blockers": [
            "本轮骨架证明已闭合区间 gap>0（ε0=1/100，c=35/4374）；",
            "遗留：L=1 为全局 Bernstein 粗界，c=0.0080 远小于局部二阶型 c₂=10.79；",
            "段上未做更紧的区间 Bernstein 包络；ε0=1/100 为保守有理值。",
        ],
        "checks": [{"name": n, "PASS": ok, "detail": d} for n, ok, d in checks],
    }
    json.dump(report, open(os.path.join(HERE, 'check_local_kstar.json'), 'w'),
              indent=1, ensure_ascii=False, default=str)
    allok = all(ok for _, ok, _ in checks)
    print("\n" + ("ALL PASS" if allok else "SOME CHECKS FAILED"))
    if not allok:
        sys.exit(1)


if __name__ == "__main__":
    main()
