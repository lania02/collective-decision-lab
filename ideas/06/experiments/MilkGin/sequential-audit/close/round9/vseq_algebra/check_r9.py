# -*- coding: utf-8 -*-
"""R9 补充核验：xA 48 次二元因子复核（120 位残差、次数、QQ 分解、模 p 次数探测）。

不改动 vseq_r9.py 主流程；结果追加到 vseq_r9.json 的 xA_side.xA48 字段。
exit 0。
"""
import os, sys, json, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod
from kkt_system import (E0A, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

t0 = time.time()
OUT = {}
mp.mp.dps = 120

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

Rt = sp.expand(sp.resultant(Gs_num, FV_num, t))
Rf = sp.factor_list(Rt)
f19 = None
for gv, mult in Rf[1]:
    if sp.Poly(gv.as_expr(), xA, s).degree(xA) == 19:
        f19 = gv.as_expr()

Hs = sp.expand(sp.resultant(H, f19, s))
hf = sp.factor_list(Hs)
star = {xA: mp.mpf("0.0641943875173785029858924451024"),
        t: mp.mpf("0.29283146582607599337251205789"),
        s: mp.mpf("0.869317680158503693373797002923")}

rows = []
g48 = None
for gv, mult in hf[1]:
    pp = sp.Poly(gv.as_expr(), xA, t, s)
    v30 = abs(sp.N(gv.as_expr().subs(star), 30))
    v120 = abs(sp.N(gv.as_expr().subs(star), 100))
    rows.append({"deg_xA": int(pp.degree(xA)), "deg_t": int(pp.degree(t)),
                 "deg_s": int(pp.degree(s)), "mult": int(mult),
                 "resid_30digit": float(v30), "resid_100digit": float(v120),
                 "bytes": len(str(gv))})
    if pp.degree(xA) == 48:
        g48 = gv.as_expr()
OUT["factors"] = rows
print("Hs factors:", rows)

if g48 is not None:
    ff = sp.factor_list(g48, domain=sp.QQ)
    OUT["QQ_factors"] = [(int(sp.Poly(g2, xA).degree()), int(m2)) for g2, m2 in ff[1]]
    Pd = sp.diff(g48, xA)
    gsq = sp.gcd(g48, sp.Poly(Pd, xA).as_expr())
    OUT["squarefree_gcd_deg"] = int(sp.Poly(gsq, xA).degree())
    OUT["coeffs_note"] = "bivariate (xA,t) 多项式，非单变量 xA 极小多项式"
    with open(os.path.join(_HERE, "xA48_bivariate.txt"), "w") as f:
        f.write("# Res_s(H,F19) 的 48 次二元因子 (xA,t)，deg_t=33，QQ 不可约因子单支\n")
        f.write(str(g48) + "\n")
    # 模 p 探测 Res_t(Pt*, g48) 次数
    jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
    ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
    Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
    modp = {}
    for p in (7, 19, 23, 163):
        try:
            Ptp = sp.Poly(Pt.as_expr(), t, domain=sp.GF(p))
            g48p = sp.Poly(sp.Poly(g48, xA, t).set_modulus(p).as_expr(), xA, t)
            Rx = sp.expand(sp.resultant(Ptp, g48p, t))
            d = sp.Poly(Rx, xA).degree(xA)
            modp[str(p)] = None if d < 0 else int(d)
        except Exception as e:
            modp[str(p)] = f"{type(e).__name__}: {e}"
    OUT["modp_res_t_Pt_g48_deg_xA"] = modp
    print("QQ factors:", OUT["QQ_factors"], " modp:", modp)

# 追加写回主 json
jp = os.path.join(_HERE, "vseq_r9.json")
j = json.load(open(jp))
j.setdefault("xA_side", {})["xA48"] = OUT
# 修正主流程 30 位求值噪声：H_s 48 因子 100 位残差
try:
    hs = j["xA_side"]["alt_pairings"]["H_s"]["factors"]
    for r in hs:
        if r["deg_xA"] == 48:
            r["resid_100digit"] = OUT["factors"][1]["resid_100digit"]
            r["note"] = "bivariate (xA,t), deg_t=33"
except Exception as e:
    j["xA_side"]["note_fix"] = str(e)
j["xA_side"]["note48"] = (
    "Res_s(H,F19) 的 48 次因子仍为二元 (xA,t) 多项式（deg_t=33），"
    "未得到单变量 xA 极小多项式；其在 HP 根处归属由 100 位残差判定。")
json.dump(j, open(jp, "w"), indent=1)
print("elapsed", round(time.time()-t0, 1), "s; json appended")
