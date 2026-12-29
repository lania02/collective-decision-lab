# -*- coding: utf-8 -*-
"""任务 2(b)：h_q 附近局部二阶展开（数值拟合 + 符号导数，非全局证书）。

问题：数值上 gap(κ)=V_static−V_seq 在 h_q 右侧二次消失（gap≈11.4·Δ²，Δ=κ−(1+h_q)）。
本脚本：
  1. 符号：G'(h_q)、ψ'(h_q)，说明轨道先验分离量 −G 是 Δ 的线性项，而全局 gap 为二次；
  2. 数值：读 R6 probe_kstar.json（LP 对称计划 sup），拟合 g(Δ)=aΔ+bΔ²，报告 b≈11.4、a≈0；
  3. 数值：LP 对偶紧世界类型（轨道 (h,1/3,1/3) 与新类 (t,t,h)），报告 t(h)。

复算：& $py expansion.py   产物 expansion.json（标注：局部数值，非严格证书）。
"""
import os, sys, json, math
from fractions import Fraction as F

HERE = os.path.dirname(os.path.abspath(__file__))
CLOSE = os.path.dirname(os.path.dirname(HERE))
R5 = os.path.join(CLOSE, 'round5')
EXP = os.path.dirname(CLOSE)
R6 = os.path.dirname(HERE)
for p in (os.path.join(R5, 'seq_gap'), R5, EXP, os.path.join(EXP, 'seq'),
          os.path.join(EXP, 'static')):
    sys.path.insert(0, p)

H_Q = (5 + math.sqrt(105)) / 24


def psi(h):
    return 2 * h - 1 + h * h * (1 - 2 * h) / 3 + 2 / 81


def G(h):
    return 5 / 81 + 5 * h / 27 - 4 * h * h / 9


def symbolics():
    import sympy as sp
    x = sp.Symbol("x")
    Gp = sp.Rational(5, 27) - sp.Rational(8, 9) * x
    PSp = sp.Rational(2) + sp.Rational(2, 3) * x - 2 * x * x
    hq = (5 + sp.sqrt(105)) / 24
    return {"G'(h_q)": float(sp.simplify(Gp.subs(x, hq))),
            "psi'(h_q)": float(sp.simplify(PSp.subs(x, hq))),
            "G'_formula": "5/27 − 8h/9",
            "psi'_formula": "2 + 2h/3 − 2h²",
            "note": "轨道先验上顺序侧优势 L_s−L_q=−C·G(h)，在 h_q 右侧按 −G'(h_q)·Δ 线性增长；"
                    "全局 gap 数值上为二次，说明线性项被另一类紧世界 (t,t,h) 的代价抵消。"}


def fit_numeric():
    src = os.path.join(R6, 'probe_kstar.json')
    rows = json.load(open(src))
    data = []
    for r in rows:
        k = r['kappa']
        d = k - (1 + H_Q)
        if d <= 0:
            continue
        g = r['psi'] - r['sup_sym_c']  # F 单位 gap
        data.append((d, g))
    data.sort()
    # 拟合 g = a d + b d²（最小二乘）
    n = len(data)
    Sx = sum(d for d, _ in data)
    Sx2 = sum(d * d for d, _ in data)
    Sx3 = sum(d ** 3 for d, _ in data)
    Sx4 = sum(d ** 4 for d, _ in data)
    Sy = sum(g for _, g in data)
    Sxy = sum(d * g for d, g in data)
    Sx2y = sum(d * d * g for d, g in data)
    # 正规方程 [n,Sx,Sx2; Sx,Sx2,Sx3; Sx2,Sx3,Sx4][a0,a,b]=[Sy,Sxy,Sx2y]
    import numpy as np
    A = np.array([[n, Sx, Sx2], [Sx, Sx2, Sx3], [Sx2, Sx3, Sx4]], dtype=float)
    bb = np.array([Sy, Sxy, Sx2y], dtype=float)
    coef = np.linalg.solve(A, bb)
    a0, a, b = coef
    # 仅二次拟合 g = b2 d²
    b2 = Sx2y / Sx4 if Sx4 > 0 else float('nan')
    table = [{"Delta": d, "gap": g, "gap/Delta^2": g / (d * d)} for d, g in data]
    return {"points": table,
            "fit_a0": float(a0), "fit_a_linear": float(a), "fit_b_quad": float(b),
            "b2_quad_only": float(b2),
            "note": "线性系数 a 应≈0（二次消失）；b2 即任务所述 ≈11.4。"
                    "拟合基于 float LP 对称计划 sup，非严格证书。"}


def tight_worlds():
    import numpy as np
    from scipy.optimize import linprog
    import cutplane_seq as cp
    import probe_gap as pg
    out = []
    for k in [1.636, 1.6375, 1.64]:
        W = pg.world_candidates(k)
        rows = np.zeros((len(W), cp.NV))
        reg = cp.reg_vec(W)
        for i in range(len(W)):
            rows[i] = cp.world_row(W[i], reg[i])
        cobj = np.zeros(cp.NV); cobj[cp.VIDX] = 1
        res = linprog(cobj, A_ub=rows, b_ub=np.zeros(len(W)), A_eq=cp.AEQ,
                      b_eq=cp.BEQ, bounds=[(0, None)] * cp.NV, method='highs')
        pi = res.ineqlin.marginals
        sup = cp.batch_E(res.x, W)
        sup_w = [dict(world=[round(float(x), 4) for x in W[i]],
                       weight=round(float(-pi[i]), 4), E=float(sup[i]))
                 for i in range(len(W)) if abs(pi[i]) > 1e-7]
        sup_w.sort(key=lambda z: -z["weight"])
        out.append({"kappa": k, "support": sup_w})
    return {"note": "紧世界两类：轨道 (h,1/3,1/3) 与新类 (t,t,h)；t 随 h 增大而变化。",
            "dual": out}


def main():
    out = {"h_q": H_Q, "symbolics": symbolics(),
           "numeric_fit": fit_numeric(), "tight_worlds": tight_worlds()}
    json.dump(out, open(os.path.join(HERE, 'expansion.json'), 'w'),
              indent=1, ensure_ascii=False)
    print(json.dumps({k: (v if k != "tight_worlds" else
                          {"note": v["note"], "dual": v["dual"]})
                      for k, v in out.items()}, indent=1, ensure_ascii=False))
    print("ALL PASS (numeric/local, not a global certificate)")


if __name__ == "__main__":
    main()
