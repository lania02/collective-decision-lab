# -*- coding: utf-8 -*-
"""R9 探针 3：复刻 R8 配对链，H_V 与 Gs/FV 消 xA；剥 (t-s) 后消 s/t，看 K(t,V) 规模。"""
import os, sys, json, time
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R7 = os.path.join(_EXP, "close", "round7", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, _R7)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

t0 = time.time()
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

E0_sub = sp.together(E0A.subs(sub_mn))
Av, Bv = sp.fraction(E0_sub)
V = sp.Symbol("V")
SV = sp.expand(V * Bv - Av)
pSV = sp.Poly(SV, xA, t, s, V)
print("H_V deg", {q.name: pSV.degree(q) for q in (xA, t, s, V)},
      "bytes", len(str(SV)), "setup", round(time.time()-t0, 1))

t1 = time.time()
RV1 = sp.expand(sp.resultant(Gs_num, SV, xA))
RV2 = sp.expand(sp.resultant(FV_num, SV, xA))
print("Res_xA time", round(time.time()-t1, 1),
      "bytes RV1/RV2:", len(str(RV1)), len(str(RV2)))

g = sp.gcd(sp.Poly(RV1, t, s), sp.Poly(RV2, t, s))
print("gcd(RV1,RV2):", g.as_expr())

def strip(PolyExpr, factor):
    P = sp.Poly(PolyExpr, t, s); f = sp.Poly(factor, t, s)
    q, rem = sp.div(P, f)
    if rem != 0:
        return None
    return q.as_expr()

# 探测公共因子 (t-s)
for PolyExpr, nm in ((RV1, "RV1"), (RV2, "RV2")):
    q, rem = sp.div(sp.Poly(PolyExpr, t, s), sp.Poly(t - s, t, s))
    print(nm, "divisible by (t-s)?", rem == 0)

RV1p = strip(RV1, t - s); RV2p = strip(RV2, t - s)
if RV1p is None or RV2p is None:
    # 退化为 gcd 提取
    gpoly = g.as_expr()
    print("fall back: gcd =", gpoly)
    RV1p = sp.div(sp.Poly(RV1, t, s), g)[0].as_expr()
    RV2p = sp.div(sp.Poly(RV2, t, s), g)[0].as_expr()
print("RV1' deg t/s:", sp.Poly(RV1p, t, s).degree(t), sp.Poly(RV1p, t, s).degree(s),
      "bytes", len(str(RV1p)))
print("RV2' deg t/s:", sp.Poly(RV2p, t, s).degree(t), sp.Poly(RV2p, t, s).degree(s),
      "bytes", len(str(RV2p)))

t2 = time.time()
KtV = sp.expand(sp.resultant(RV1p, RV2p, s))
KtV = sp.Poly(KtV, t, V)
print("\nRes_s(RV1',RV2') time", round(time.time()-t2, 1),
      "deg t=", KtV.degree(t), "deg V=", KtV.degree(V), "bytes", len(str(KtV.as_expr())))

LsV = sp.expand(sp.resultant(RV1p, RV2p, t))
LsV = sp.Poly(LsV, s, V)
print("Res_t time", round(time.time()-t2, 1),
      "deg s=", LsV.degree(s), "deg V=", LsV.degree(V), "bytes", len(str(LsV.as_expr())))

# 数值核验 K(t*,V*) 近零
jr8 = json.load(open(os.path.join(_R8, "vseq_r8.json")))
ct = [int(c) for c in jr8["irreducible_check"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr8["irreducible_check"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s, domain=sp.QQ)
tstar = mp.mpf("0.292831465826075993"); sstar = mp.mpf("0.869317680158503693")
Vstar = mp.mpf("0.082622665854870200")
print("\nK(t*,V*) =", sp.N(KtV.as_expr().subs({t: tstar, V: Vstar}), 10))
print("L(s*,V*) =", sp.N(LsV.as_expr().subs({s: sstar, V: Vstar}), 10))

# 试 T(V) = Res_t(Pt*, K)
t3 = time.time()
T = sp.expand(sp.resultant(Pt.as_expr(), KtV.as_expr(), t))
T = sp.Poly(sp.expand(T), V)
print("\nRes_t(Pt*, K) time", round(time.time()-t3, 1), "deg V=", T.degree(),
      "bytes", len(str(T.as_expr())))
if T.degree() <= 200:
    ff = sp.factor_list(T.as_expr(), domain=sp.QQ)
    print("content", ff[0], "factors:", [(g.degree(), m) for g, m in ff[1]])
    for gv, mult in ff[1]:
        val = abs(sp.N(gv.as_expr().subs(V, Vstar), 30))
        print("  deg", gv.degree(), "mult", mult, "|P(V*)|=", sp.N(val, 3))
print("total", round(time.time()-t0, 1), "s")
