# -*- coding: utf-8 -*-
"""R7 主交付：κ=2 下 V_seq 的驻点方程组、数值解、LLL 闭式猜测与消元可行性记录。

口径（MODEL.md / poly3）：c=1/5；3 参对称计划 (mA,nB,w)，v=1-nB-w，最优 v=0 边界。
本脚本只做符号构造 + 数值诊断 + LLL 关系扫描；不产出 Fraction 严格证书。

复算：python vseq_algebra.py   （exit 0；结果写 vseq_algebra.json）
"""
import os, sys, json, time
from fractions import Fraction as F
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        eA_m, eA_nw, eB_m, eB_nw, xA, t, s, m, n, lam,
                        EQ, SYMS)

t_start = time.time()

# ---------- 1. 数值解 KKT ----------
guess = {xA: 0.064194, t: 0.292831, s: 0.869318,
         m: 0.036679, n: 0.598164, lam: 0.11337}
sol = sp.nsolve(EQ, SYMS, [guess[v] for v in SYMS], tol=1e-30, maxsteps=200)
sub = dict(zip(SYMS, sol))
V_acc = sp.N(E0A.subs(sub), 60)
V_F = V_acc / sp.Rational(1, 5)
resid = [float(abs(e.subs(sub))) for e in EQ]

sol_num = {q.name: float(sub[q]) for q in SYMS}
sol_num["V_acc"] = float(V_acc)
sol_num["V_F"] = float(V_F)
print("KKT 数值解:", {k: round(v, 8) for k, v in sol_num.items()})
print("最大残差:", max(resid))

# ---------- 2. LLL 整数关系扫描（手写 LLL，诊断） ----------
def lll(B, delta=F(99, 100)):
    nn = len(B); mm = len(B[0])
    B = [[F(x) for x in row] for row in B]
    def gs():
        Bs = []; mu = [[F(0)]*nn for _ in range(nn)]; nrm = [F(0)]*nn
        for i in range(nn):
            v = B[i][:]
            for j in range(i):
                mu[i][j] = sum(B[i][k]*Bs[j][k] for k in range(mm))/nrm[j]
                v = [v[k]-mu[i][j]*Bs[j][k] for k in range(mm)]
            Bs.append(v); nrm[i] = sum(x*x for x in v)
        return Bs, mu, nrm
    Bs, mu, nrm = gs(); k = 1; it = 0
    while k < nn and it < 5000:
        it += 1
        for j in range(k-1, -1, -1):
            if abs(mu[k][j]) > F(1, 2):
                num, den = mu[k][j].numerator, mu[k][j].denominator
                qv = (num+den//2)//den if num >= 0 else -((-num+den//2)//den)
                B[k] = [B[k][x]-qv*B[j][x] for x in range(mm)]
                Bs, mu, nrm = gs()
        if nrm[k] >= (delta-mu[k][k-1]**2)*nrm[k-1]:
            k += 1
        else:
            B[k], B[k-1] = B[k-1], B[k]; Bs, mu, nrm = gs(); k = max(k-1, 1)
    return [[int(x) for x in row] for row in B]


v = float(V_F)
P = 60
lll_rows = []
for d in range(1, 13):
    rows = []
    for i in range(d+1):
        row = [0]*(d+1) + [int(round(v**i*10**P))]
        row[i] = 1; rows.append(row)
    red = lll(rows)
    best = min(red, key=lambda r: sum(z*z for z in r[:d+1]))
    c = best[:d+1]
    res = sum(ci*v**i for i, ci in enumerate(c))
    bit = max((abs(x).bit_length() for x in c), default=0)
    lll_rows.append({"degree": d, "coeffs": c, "residual": res,
                     "max_coeff_bits": bit})
    print(f"LLL d={d:2d} residual={res:.3e} coeffs={c}")

# ---------- 3. 简单闭式猜想检验（数值对照） ----------
psi = lambda h: 2*h-1 + h*h*(1-2*h)/3 + 2/81
Vstatic_F = 0.478716  # PAPER §15 静态松域常数（F 单位）
conjectures = {
    "psi(1)": float(psi(1)),
    "V_F/Vstatic_F": v/Vstatic_F,
    "V_acc/(1-2c)": float(V_acc/(1-2*F(1,5))),
    "V_F - 2*V_acc": v - 2*float(V_acc),
}
print("猜想对照:", conjectures)

# ---------- 3b. λ 显式消去 ----------
lam_sol = sp.solve(F_m, lam)[0]
Fn_sub = sp.together(F_n.subs(lam, lam_sol))
Fn_num, _ = sp.fraction(Fn_sub)
Fn_factors = [str(f) for f in sp.factor_list(Fn_num)[1]]
Fn_deg = {q.name: sp.Poly(Fn_num, xA, t, s, m, n).degree(q) for q in (xA, t, s, m, n)}
print("λ =", sp.simplify(lam_sol))
print("F_n-sub 因子:", Fn_factors, "次数:", Fn_deg)

# ---------- 4. 系统次数摘要 ----------
deg = {}
for name, E in (("E0A", E0A), ("E3B", E3B)):
    PP = sp.Poly(E, *SYMS)
    deg[name] = {q.name: PP.degree(q) for q in SYMS}
sys_degrees = {
    "inner": {"gA_x": "线性于 m,n；三次于 xA",
              "gB_t/gB_s": "线性于 m,n；二次于 t,s"},
    "outer": "F_m,F_n 线性于 lam；线性于 m,n",
    "value": "F_V = E0A-E3B",
    "expr_degrees": deg,
}

out = {
    "kappa": 2, "h": 1, "c": "1/5",
    "policy": "3 参对称族 (mA,nB,w)，v=1-nB-w，驻点 v=0 边界",
    "kkt_solution": sol_num,
    "kkt_residual_max": max(resid),
    "active_strata": {
        "A": "r=(xA,xA,xA) chamber0(MAJ)",
        "B": "r=(t,t,s) chamber3(J3)，p2/p3 为 S3 置换",
    },
    "stationarity_equations": {
        "inner_A": str(gA_x), "inner_B_t": str(gB_t), "inner_B_s": str(gB_s),
        "outer_m": str(F_m), "outer_n": str(F_n), "value": str(F_V),
    },
    "lambda_elim": {"lambda_expr": str(sp.simplify(lam_sol)),
                     "Fn_sub_numerator_factors": Fn_factors,
                     "Fn_sub_degrees": Fn_deg,
                     "note": "F_n 消 λ 后分子与 m,n 无关；剩余 r 方程 H(xA,t,s)"},
    "system_degrees": sys_degrees,
    "lll_scan": lll_rows,
    "conjectures_numeric": conjectures,
    "elimination_status": {
        "sympy_solve_full_6var": "未在预算内返回（挂起，记录为失败点）",
        "after_mn_elim": "由 gA_x,gB_t 解 m,n 为 xA,t,s 的有理式；gB_s 一致性分子次数 4",
        "after_lambda_elim": "F_m 显式解 λ；F_n 代入后分子与 m,n 无关，因子含边界 (xA-1)(2xA-1)，剩余 H 三次于 xA/t、二次于 s",
        "resultant_chain": "未完成：消去 t,s,xA 需多变量 resultant，次数与系数膨胀超出本轮预算",
        "minpoly_conclusion": "未取得 V_seq(2) 的精确极小多项式；[数值] V_F≈0.41311333",
    },
    "known_bounds": {"LP_value_acc": 0.08262262004,
                     "paper_interval_acc": [0.08262261563, 0.08262339847]},
    "elapsed_s": round(time.time()-t_start, 1),
}

with open(os.path.join(_HERE, "vseq_algebra.json"), "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)
print("\nwritten vseq_algebra.json；用时", out["elapsed_s"], "s")
