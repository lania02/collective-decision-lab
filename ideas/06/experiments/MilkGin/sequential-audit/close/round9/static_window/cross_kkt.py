# -*- coding: utf-8 -*-
"""R9 任务(c)：交叉点 F_s(mix)=cψ 的 KKT/代数刻画（尽力；数值部分不进证明链）。

- 数值扫描：候选世界集上 LP 极小极大值 V(κ) 与 ψ(h) 的差，定位符号区间。
- LP 对偶：活跃最坏世界与对偶乘子。
- 对称 ansatz 消元：面 d_k=1+h 上 r=(t,t,2t−h)，f 退化为 t 的一元多项式；
  交叉条件 f=ψ 与驻点 df/dt=0 写成代数方程，sympy 尝试隔离根。
做不到严格夹逼的部分明确标 [未闭合]。
"""
import os, sys, itertools, json
from fractions import Fraction as F
import numpy as np
import sympy as sp
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r9_common as R9
import probe_static_full2 as P2


def lp_value(kappa, ngrid=25, nface=31, nline=121, iters=15):
    h = float(kappa) - 1
    W = P2.candidate_worlds(h, ngrid=ngrid, nface=nface, nline=nline)
    last = None
    for _ in range(iters):
        M = P2.E_matrix(W).T
        nw, ns = M.shape
        cobj = np.zeros(ns + 1); cobj[-1] = 1.0
        res = linprog(cobj, A_ub=np.hstack([M, -np.ones((nw, 1))]), b_ub=np.zeros(nw),
                      A_eq=np.hstack([np.ones((1, ns)), np.zeros((1, 1))]), b_eq=[1.0],
                      bounds=[(0, None)] * ns + [(None, None)], method="highs")
        if res.x is None:
            continue
        x = res.x[:ns]; t = res.x[-1]
        A = P2.tables(x); v = P2.E_mix(W, A); wpt = W[int(v.argmax())]
        if last is not None and v.max() - t < 1e-10:
            break
        last = (t, v.max())
        if np.min(np.abs(W - wpt).max(axis=1)) > 1e-9:
            W = np.vstack([W, wpt.reshape(1, 3)])
    # 对偶：活跃世界 λ（约束 Mx≤t 对应对偶；简化报告活跃集索引）
    active = np.where(np.isclose(v, v.max(), atol=1e-8))[0]
    return dict(t=float(t), sup=float(v.max()), wpt=wpt.tolist(),
                active=active.tolist(), n_world=len(W))


def _safe_lp(kappa, **kw):
    try:
        return lp_value(kappa, **kw)
    except Exception:
        return None


def _safe_lp(kappa, **kw):
    try:
        return lp_value(kappa, **kw)
    except Exception:
        return None


def symbolic_reduction(wd, wp, kappa):
    """对称面 ansatz：J2 chamber，r=(t,t,2t−h)；返回一元多项式与驻点方程。"""
    h = kappa - 1
    polys = R9.polys_f(wd, wp)
    poly = polys["J2"]
    t = sp.symbols("t")
    r = [t, t, 2 * t - h]
    expr = 0
    for (a, b, c), v in poly.items():
        expr += sp.Rational(v.numerator, v.denominator) * r[0]**a * r[1]**b * r[2]**c
    f = sp.simplify(expr)
    df = sp.simplify(sp.diff(f, t))
    psi = R9.psi_of(h)
    cross = sp.simplify(f - sp.Rational(psi.numerator, psi.denominator))
    return dict(h=str(h), f_t=str(f), df_t=str(df), cross_eq=str(cross),
                f_coeffs=sp.Poly(f, t).all_coeffs(),
                df_coeffs=sp.Poly(df, t).all_coeffs())


def main():
    scan = {}
    for k1000 in list(range(16600, 16701, 2)) + list(range(16700, 17210, 50)):
        k = F(k1000, 10000)
        r = _safe_lp(k)
        if r is None:
            print(f"κ={float(k):.3f} LP 失败，跳过"); continue
        psi = float(R9.psi_of(k - 1))
        scan[str(k)] = dict(V=r["sup"], psi=psi, diff=r["sup"] - psi, wpt=r["wpt"],
                            active_n=len(r["active"]))
        print(f"κ={float(k):.3f} V={r['sup']:.7f} ψ={psi:.7f} diff={r['sup']-psi:+.2e} "
              f"wpt={np.round(r['wpt'],4).tolist()} 活跃={len(r['active'])}")

    # 代表计划的对称 ansatz 消元（1.672 LP 计划）
    sym = symbolic_reduction(F(7, 24), F(1, 24), F(1672, 1000))
    print("\n对称面 ansatz (J2, r=(t,t,2t−h)):")
    print("  f(t) =", sym["f_t"])
    print("  df/dt =", sym["df_t"])
    print("  f−ψ =", sym["cross_eq"])
    # 数值求驻点（仅诊断）
    t = sp.symbols("t")
    df = sp.sympify(sym["df_t"])
    roots = sp.nroots(df, n=20)
    print("  df/dt 数值根:", [round(float(x), 5) for x in roots])

    # 数值括号：最后一个 diff≥−1e-7 与第一个 diff<−1e-7
    keys = sorted(scan.keys(), key=lambda s: F(s))
    last_nonneg = next((k for k in reversed(keys) if scan[k]["diff"] >= -1e-7), None)
    first_neg = next((k for k in keys if scan[k]["diff"] < -1e-7), None)
    bracket = [last_nonneg, first_neg]
    out = dict(scan=scan, symbolic=sym,
               crossing_bracket_numeric=bracket,
               status="[未闭合] 固定计划一元化完成；计划权重与最坏世界联合消元未完成，"
                      "未得到交叉点的精确代数方程或区间夹逼",
               note="候选世界集上的数值扫描，非域上界；活跃支：h≤2/3 为 3 对角支(V=ψ)，"
                    "h>2/3 为 6 支撑支(V<ψ)")
    json.dump(out, open(os.path.join(HERE, "cross_kkt.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=1, default=str)


if __name__ == "__main__":
    main()
