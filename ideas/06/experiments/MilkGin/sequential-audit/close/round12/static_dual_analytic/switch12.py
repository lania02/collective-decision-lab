# -*- coding: utf-8 -*-
"""R12 切换点：κ_entry（q 0→正）与 κ_switch（I→II）细网格 + 区间符号检验 + q=0 面约化系统。

分层：
  - 数值层（float 优化器，仅定位）：fast_eval.optimize 的 q / 活动集 a11；
  - 严格层（Fraction 区间端点）：KKT 族根 q 盒区间符号、Krawczyk 包含状态；
  - 面支诊断：q 固定 0 的 2×2 约化 KKT（t, μ），精确有理逆 + 2×2 Krawczyk 包含；
    仅诊断面内驻点唯一性，不代表全局最优性，未闭合项在 RESULT.md 标 OPEN。
"""
import os, sys, json
import numpy as np
import sympy as sp
from fractions import Fraction as F

EXP = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
R8 = os.path.join(EXP, "close", "round8", "static_dual_analytic")
R9 = os.path.join(EXP, "close", "round9", "static_dual_analytic")
R11 = os.path.join(EXP, "close", "round11", "static_dual_analytic")
sys.path.insert(0, EXP); sys.path.insert(0, R8); sys.path.insert(0, R9); sys.path.insert(0, R11)

import kkt_mu, rigid, fast_eval  # noqa: E402
from ivutil import IV, iev  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
GUESSES = {"I": [0.30, 0.07, 0.045, 0.63], "II": [0.31, 0.05, 0.09, 0.55]}
QB_R = 0.0003
QB_R_FINE = 0.0001
QB_R_VFINE = 0.00005

# ---- q=0 面约化系统（2×2：变量 t, μ；q=0，q0 固定为族内值）----
_T, _MU = sp.symbols("t mu", real=True)


def _face_system(regime):
    """返回符号 (F0, F1, Jsym)；h/q0/q/t/μ 全部保持符号，由调用方代入。"""
    b = kkt_mu.build(regime)
    F0 = b["F"][0]
    gA_t = b["gA"][0]
    gB_t = b["gB"][0]
    F1 = _MU * gA_t + (1 - _MU) * gB_t
    J = sp.Matrix([[sp.diff(F0, _T), sp.diff(F0, _MU)],
                   [sp.diff(F1, _T), sp.diff(F1, _MU)]])
    return F0, F1, J


def face_root(regime, hf, q0v, t_guess, mu_guess):
    from scipy.optimize import least_squares
    F0, F1, _ = _face_system(regime)
    num_subs = {kkt_mu.h: hf, kkt_mu.q0: q0v, kkt_mu.q: 0}
    f0 = sp.lambdify((_T, _MU), F0.subs(num_subs), "numpy")
    f1 = sp.lambdify((_T, _MU), F1.subs(num_subs), "numpy")

    def resid(x):
        return [float(f0(x[0], x[1])), float(f1(x[0], x[1]))]

    best = None
    for s in ([t_guess, mu_guess], [0.28, 0.35], [0.25, 0.5], [0.30, 0.6]):
        r = least_squares(resid, x0=np.array(s), method="trf",
                           bounds=([0, 0], [hf, 1]), ftol=1e-13, xtol=1e-13)
        if best is None or r.cost < best.cost:
            best = r
    return [float(best.x[0]), float(best.x[1])], float(best.cost)


def _det2(M):
    return M[0][0] * M[1][1] - M[0][1] * M[1][0]


def _inv2(M):
    d = _det2(M)
    if d == 0:
        raise ZeroDivisionError("singular face Jacobian")
    return [[M[1][1] / d, -M[0][1] / d], [-M[1][0] / d, M[0][0] / d]], d


def face_krawczyk(regime, hf, q0v, t_guess, mu_guess, r_t=0.0005, r_mu=0.0025):
    """2×2 面支 Krawczyk 包含（Fraction 端点）。返回诊断 dict。"""
    F0, F1, Jsym = _face_system(regime)
    xf, cost = face_root(regime, hf, q0v, t_guess, mu_guess)
    t0 = F(xf[0]).limit_denominator(10 ** 6)
    mu0 = F(xf[1]).limit_denominator(10 ** 6)
    h0 = F(hf).limit_denominator(10 ** 6)
    q0f = F(q0v).limit_denominator(10 ** 6)
    subs = {kkt_mu.h: h0, kkt_mu.q0: q0f, kkt_mu.q: F(0)}
    J0 = [[rigid.to_frac(Jsym[i, j].subs(subs).subs({_T: t0, _MU: mu0}))
           for j in range(2)] for i in range(2)]
    Y, det = _inv2(J0)
    g0 = [F(sp.simplify(f.subs(subs).subs({_T: t0, _MU: mu0}))) for f in (F0, F1)]
    c = [t0 - Y[0][0] * g0[0] - Y[0][1] * g0[1],
         mu0 - Y[1][0] * g0[0] - Y[1][1] * g0[1]]
    X = [IV(t0 - F(r_t), t0 + F(r_t)), IV(mu0 - F(r_mu), mu0 + F(r_mu))]
    subs_iv = {kkt_mu.h: h0, kkt_mu.q0: q0f, kkt_mu.q: F(0),
               _T: X[0], _MU: X[1]}
    Jiv = [[iev(Jsym[i, j], subs_iv) for j in range(2)] for i in range(2)]
    K, in_box = [], []
    for i in range(2):
        Ci = []
        for k in range(2):
            acc = IV(F(1 if i == k else 0), F(1 if i == k else 0))
            for j in range(2):
                acc = acc - Y[i][j] * Jiv[j][k]
            Ci.append(acc)
        Ki = IV(c[i], c[i])
        for k in range(2):
            d = X[k] - IV(t0 if k == 0 else mu0, t0 if k == 0 else mu0)
            Ki = Ki + Ci[k] * d
        K.append(Ki)
        in_box.append(X[i].strictly_contains(Ki))
    # q 方向混合梯度 F3 = μ gA_q + (1−μ) gB_q 在 q=0 面上的区间符号
    b = kkt_mu.build(regime)
    gA_q = b["gA"][2].subs({kkt_mu.q: 0})
    gB_q = b["gB"][2].subs({kkt_mu.q: 0})
    F3 = _MU * gA_q + (1 - _MU) * gB_q
    f3_iv = iev(F3, subs_iv)
    return dict(regime=regime, hf=hf, q0=str(q0f), root=[str(t0), str(mu0)],
                cost=cost, inclusion=bool(all(in_box)), in_box=in_box,
                det=str(det), F3_q0=[str(f3_iv.lo), str(f3_iv.hi)],
                gA_q0=[str(iev(gA_q, subs_iv).lo), str(iev(gA_q, subs_iv).hi)],
                gB_q0=[str(iev(gB_q, subs_iv).lo), str(iev(gB_q, subs_iv).hi)])


def kkt_q_sign(regime, hf, qb=QB_R):
    """KKT 族根 q 区间符号 + 包含状态。lo>0→positive；hi≤0→zero；否则 straddle。"""
    xf, cost, _ = kkt_mu.numeric_root(regime, hf, GUESSES[regime])
    h0, x0 = rigid.exact_root(hf, xf)
    J0 = rigid.exact_J(regime, h0, x0)
    Y, det = rigid.exact_inv(J0)
    radius = (0.0005, 0.00025, qb, 0.0025)
    h_iv = IV(hf - 0.005, hf + 0.005)
    kr = rigid.krawczyk(regime, h0, x0, radius, h_iv=h_iv, Y=Y, J0=J0)
    qlo = x0[2] - F(qb)
    qhi = x0[2] + F(qb)
    sign = "positive" if qlo > 0 else ("zero" if qhi <= 0 else "straddle")
    return dict(q_center=float(x0[2]), q_lo=str(qlo), q_hi=str(qhi),
                sign=sign, cost=float(cost), inclusion=kr["inclusion"],
                root=[str(v) for v in x0])


def entry_grid():
    out = {}
    for k in np.arange(1.690, 1.7021, 0.00025):
        hf = k - 1
        o = fast_eval.optimize(hf)
        kkt = kkt_q_sign("I", hf, QB_R)
        kkt_fine = kkt_q_sign("I", hf, QB_R_FINE)
        kkt_vfine = kkt_q_sign("I", hf, QB_R_VFINE)
        out[f"{k:.4f}"] = dict(q=o["q"], q0=o["q0"], t=o["t"], L=o["L"],
                               kkt=kkt, kkt_fine=kkt_fine, kkt_vfine=kkt_vfine)
    return out


def face_probe():
    """q=0 面约化系统在 entry 左侧若干点的包含诊断。"""
    out = {}
    for k in [1.690, 1.693, 1.695, 1.6955]:
        hf = k - 1
        o = fast_eval.optimize(hf)
        try:
            r = face_krawczyk("I", hf, o["q0"], o["t"], 0.31)
        except Exception as e:  # 记录失败路线，不中断
            r = dict(regime="I", hf=hf, inclusion=False, error=f"{type(e).__name__}: {e}")
        out[f"{k:.4f}"] = r
    return out


def switch_grid():
    out = {}
    for k in np.arange(1.755, 1.8001, 0.000625):
        hf = k - 1
        o = fast_eval.optimize(hf)
        E, meta = fast_eval.all_E(hf, o["t"], o["q0"], o["q"])
        act = [meta[i] for i in range(len(E)) if E[i] <= E.min() + 1e-9]
        a11 = sorted({int(r[3]) for _, r in act if len(r) == 4})
        if a11 == [0]:
            regime = "I"
        elif set(a11) <= {1, 2, 3}:
            regime = "II"
        else:
            regime = "mixed"
        out[f"{k:.4f}"] = dict(q=o["q"], q0=o["q0"], t=o["t"], L=o["L"],
                               n_active=len(act), a11=a11, regime=regime)
    return out


def main():
    entry = entry_grid()
    face = face_probe()
    switch = switch_grid()
    qs = sorted((float(k), v["q"]) for k, v in entry.items())
    left = [k for k, q in qs if q <= 1e-9]
    right = [k for k, q in qs if q > 1e-9]
    bracket = dict(left_last=left[-1] if left else None,
                   right_first=right[0] if right else None)
    for tag in ("kkt", "kkt_fine", "kkt_vfine"):
        kk = sorted((float(k), v[tag]["sign"]) for k, v in entry.items())
        z = [k for k, s in kk if s == "zero"]
        p = [k for k, s in kk if s == "positive"]
        bracket[f"{tag}_zero_last"] = z[-1] if z else None
        bracket[f"{tag}_pos_first"] = p[0] if p else None
        inc = [k for k, v in entry.items() if v[tag]["sign"] == "positive" and v[tag]["inclusion"]]
        bracket[f"{tag}_inc_first"] = min(inc) if inc else None

    json.dump({"entry": entry, "face": face, "switch": switch, "entry_bracket": bracket},
              open(os.path.join(HERE, "switch_r12.json"), "w", encoding="utf-8"),
              indent=1, ensure_ascii=False)
    print("entry bracket:", json.dumps(bracket, ensure_ascii=False))
    for k, v in switch.items():
        print(f"κ={k}: {v['regime']} n={v['n_active']} a11={v['a11']} L={v['L']:.5f}")


if __name__ == "__main__":
    main()
