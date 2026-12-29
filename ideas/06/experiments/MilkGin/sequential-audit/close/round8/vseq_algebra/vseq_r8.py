# -*- coding: utf-8 -*-
"""R8：V_seq(2) KKT 系统解析消元、候选极小多项式核验与多解检查。

流程（可复算，exit 0）：
  1. mpmath 120 位 Newton 细化 KKT 数值根；
  2. 消 m,n,λ 后得 r-only 三式；消 xA 后剥离公共因子 (t-s)，
     再对 s / t 做结式；因子分解并在高精度根上定位候选因子；
  3. 候选多项式 QQ 分解 + 模 p distinct-degree + 实根计数；
  4. scipy 多起点 KKT，统计对称驻点个数；
  5. 结果落 vseq_r8.json。

[已证] 部分为符号构造/严格代数；[数值] 为数值诊断；[未闭合] 为未取得项。
"""
import os, sys, json, time
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import root

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam, SYMS, EQ)

OUT = {"round": 8, "kappa": 2, "h": 1, "c": "1/5"}
t0 = time.time()

# ---------- 1. 高精度 KKT 根 ----------
mp.mp.dps = 120
FUN = [sp.lambdify(SYMS, e, "mpmath") for e in EQ]
JF = [[sp.lambdify(SYMS, sp.diff(e, v), "mpmath") for v in SYMS] for e in EQ]

def kkt_resid(y):
    return [mp.mpf(f(*y)) for f in FUN]

guess = [0.0641943875, 0.2928314658, 0.8693176802,
         0.0366787371, 0.5981640076, 0.1133702531]
y = [mp.mpf(str(x)) for x in guess]
for _ in range(20):
    fy = kkt_resid(y)
    if mp.norm(fy, 2) < mp.mpf("1e-100"):
        break
    A = mp.matrix([[mp.mpf(g(*y)) for g in row] for row in JF])
    dy = mp.lu_solve(A, mp.matrix([-v for v in fy]))
    y = [y[i] + dy[i] for i in range(6)]
hp = dict(zip(SYMS, y))
resid_hp = float(mp.norm(kkt_resid(y), 2))
V_acc = mp.mpf(sp.N(E0A.subs(hp), 100))
V_F = V_acc * 5
OUT["kkt_hp"] = {v.name: mp.nstr(val, 30) for v, val in hp.items()}
OUT["kkt_hp"]["V_acc"] = mp.nstr(V_acc, 30)
OUT["kkt_hp"]["V_F"] = mp.nstr(V_F, 30)
OUT["kkt_hp"]["residual_max"] = resid_hp
print("HP residual =", resid_hp)
print("V_acc =", mp.nstr(V_acc, 25), " V_F =", mp.nstr(V_F, 25))

# ---------- 2. 符号消元 ----------
def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)
A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in (gA_x, gB_t)])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in (gA_x, gB_t)])
mn = A.inv() * b
sub_mn = {m: mn[0], n: mn[1]}
lam_sol = sp.solve(F_m, lam)[0]
Fn_num, _ = sp.fraction(sp.together(F_n.subs(lam, lam_sol).subs(sub_mn)))
fac = sp.factor_list(Fn_num)[1]
H = [f for f, _ in fac if f not in (xA - 1, 2*xA - 1)][0]
Gs_num, _ = sp.fraction(sp.together(gB_s.subs(sub_mn)))
FV_num, _ = sp.fraction(sp.together(F_V.subs(sub_mn)))

elim = {}
for nm, P in (("H", H), ("Gs", Gs_num), ("FV", FV_num)):
    pp = sp.Poly(sp.expand(P), xA, t, s)
    elim[nm] = {"deg": {q.name: pp.degree(q) for q in (xA, t, s)},
                 "bytes": len(str(P))}
t1 = time.time()
R1 = sp.expand(sp.resultant(H, Gs_num, xA))
R2 = sp.expand(sp.resultant(H, FV_num, xA))
def strip(PolyExpr, factor):
    P = sp.Poly(PolyExpr, t, s); f = sp.Poly(factor, t, s)
    q, rem = sp.div(P, f); assert rem == 0
    return q.as_expr()
R1p = strip(R1, t - s); R2p = strip(R2, t - s)
elim["R1p"] = {"deg": {q.name: sp.Poly(R1p, t, s).degree(q) for q in (t, s)},
               "bytes": len(str(R1p))}
elim["R2p"] = {"deg": {q.name: sp.Poly(R2p, t, s).degree(q) for q in (t, s)},
               "bytes": len(str(R2p))}
elim["stage_resultant_xA_s"] = round(time.time() - t1, 1)

# ---------- 3. 结式因子分解 + 高精度定位 ----------
def real_roots(Pexpr, var, lo=0, hi=1, ngrid=2000):
    f = sp.lambdify(var, Pexpr, "mpmath")
    roots = []
    for i in range(ngrid):
        x0 = mp.mpf(lo + (hi-lo)*i/ngrid)
        x1 = mp.mpf(lo + (hi-lo)*(i+1)/ngrid)
        try:
            if f(x0) * f(x1) < 0:
                roots.append(mp.findroot(f, (x0, x1)))
        except Exception:
            pass
    return roots

candidates = {}
for elim_var, out_var, star in ((s, t, hp[t]), (t, s, hp[s])):
    t2 = time.time()
    R = sp.expand(sp.resultant(R1p, R2p, elim_var))
    Rf = sp.factor_list(R)
    rows = []
    for gv, mult in Rf[1]:
        ex = gv.as_expr()
        val = sp.N(ex.subs(out_var, star), 30)
        resid = float(abs(val))
        gp = sp.Poly(ex, out_var)
        rows.append({"deg": int(gp.degree()), "mult": int(mult), "resid": resid,
                     "coeffs_desc": [str(c) for c in gp.all_coeffs()]})
    rows.sort(key=lambda r: r["resid"])
    candidates[out_var.name] = rows
    print(f"\nRes_{elim_var} → var {out_var.name} (time {time.time()-t2:.1f}s):")
    for r in rows:
        print(f"  deg={r['deg']:2d} mult={r['mult']:2d} resid={r['resid']:.3e}")

OUT["elimination"] = elim
OUT["candidates"] = candidates
OUT["elapsed_s"] = round(time.time() - t0, 1)

# ---------- 4. 候选多项式不可约性（QQ + 模 p）+ 实根 ----------
irreducible = {}
for var, rows in candidates.items():
    best = rows[0]
    if best["resid"] < 1e-4:
        coeffs = [int(c) for c in best["coeffs_desc"]]
        P = sp.Poly.from_list(coeffs, sp.Symbol(var), domain=sp.QQ)
        ff = sp.factor_list(P, domain=sp.QQ)
        modp = {}
        for p in (7, 19, 23, 65521):
            f = mpmod.mmod(list(reversed(coeffs)), p)
            sdf = mpmod.distinct_degree(f, p)
            modp[p] = {"deg": len(coeffs) - 1, "distinct_deg": [k for k, _ in sdf]}
        roots = real_roots(P.as_expr(), sp.Symbol(var))
        star = hp[sp.Symbol(var)]
        near = [r for r in roots if abs(r-star) < mp.mpf("1e-4")]
        irreducible[var] = {
            "best_deg": P.degree(),
            "QQ_factors": [(int(g.degree()), int(m)) for g, m in ff[1]],
            "resid": best["resid"],
            "coeffs_desc": best["coeffs_desc"],
            "modp": modp,
            "real_roots_01": [mp.nstr(r, 18) for r in roots],
            "real_root_count": len(roots),
            "near_star_count": len(near),
        }
OUT["irreducible_check"] = irreducible

# ---------- 5. xA 侧独立结式尝试（记录失败边界） ----------
Rt = sp.expand(sp.resultant(Gs_num, FV_num, t))
Rf = sp.factor_list(Rt)
xA_star = hp[xA]; s_star = hp[s]
xA_rows = []
for gv, mult in Rf[1]:
    gp = sp.Poly(gv.as_expr(), xA, s)
    val = sp.N(gv.as_expr().subs({xA: xA_star, s: s_star}), 30)
    xA_rows.append({"deg_xA": int(gp.degree(xA)), "deg_s": int(gp.degree(s)),
                    "mult": int(mult), "resid": float(abs(val))})
xA_rows.sort(key=lambda r: r["resid"])
OUT["xA_side"] = {"factors": xA_rows,
                  "note": "19 次因子为 xA* 最近候选；再与 H 对 s 结式后仅剩虚假线性因子，"
                          "未得到单变量 xA 极小多项式（未闭合）"}

# 43 次多项式模 p 扫描（找不可约佐证）
primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59,
          61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131)
modp_scan = {}
for var in ("t", "s"):
    coeffs = [int(c) for c in OUT["irreducible_check"][var]["coeffs_desc"]]
    rows = {}
    for p in primes:
        f = mpmod.mmod(list(reversed(coeffs)), p)
        if len(f) - 1 < OUT["irreducible_check"][var]["best_deg"]:
            rows[p] = "leading reduced"
            continue
        sdf = mpmod.distinct_degree(f, p)
        rows[p] = [k for k, _ in sdf]
    modp_scan[var] = rows
OUT["modp_scan"] = modp_scan

# ---------- 6. 多起点 KKT 统计（数值诊断，非证书） ----------
def solve_num(guess0):
    f = lambda y: [float(f(*y)) for f in FUN]
    return root(f, guess0, method="hybr", options={"maxfev": 20000, "xtol": 1e-13})

starts = []
for gx in (0.05, 0.064, 0.1):
    for gt in (0.2, 0.293, 0.4):
        for gs_ in (0.7, 0.87, 0.95):
            starts.append([gx, gt, gs_, 0.04, 0.6, 0.5])
found = []
for g0 in starts:
    sol = solve_num(g0)
    if sol.success:
        found.append([round(float(v), 9) for v in sol.x])
found = np.array(found)
uniq = []
for row in found:
    if all(np.max(np.abs(row - u)) > 1e-6 for u in uniq):
        uniq.append(row)
OUT["multistart"] = {"starts": len(starts), "converged": int(len(found)),
                     "distinct": int(len(uniq)),
                     "solutions": [list(map(float, u)) for u in uniq]}
print("\nmultistart: converged", len(found), "distinct", len(uniq))

json.dump(OUT, open(os.path.join(_HERE, "vseq_r8.json"), "w"), indent=1)
print("\nelapsed", OUT["elapsed_s"], "s; json written")
