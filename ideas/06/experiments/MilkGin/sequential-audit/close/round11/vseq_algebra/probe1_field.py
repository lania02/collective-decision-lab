# -*- coding: utf-8 -*-
"""R11 探针 1：验证 F_{p^43} 域上 K_p(V) 因子分解可行性。
加载 R10 K_expr.txt 与 Pt 系数；p=163；把 K 看作 L[V] 多项式，
L=F_p[t]/(Pt_p)；打印各 V 次系数在 L 中的规模与退化情况。
"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R8 = os.path.join(_EXP, "close", "round8", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod

t, s, V = sp.symbols("t s V")

jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
cs = [int(c) for c in jr10["audit"]["s"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ps = sp.Poly.from_list(cs, s if False else sp.Symbol("s"), domain=sp.QQ)

t0 = time.time()
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
K = sp.Poly(Kexpr, t, V)
print(f"parse K deg_t={K.degree(t)} deg_V={K.degree(V)} bytes={len(Ktxt)} {time.time()-t0:.1f}s", flush=True)

p = 163
dom = sp.GF(p)
Kp = sp.Poly(Kexpr, t, V, domain=dom)
Ptp = sp.Poly(Pt.as_expr(), t, domain=dom)
print("Kp deg", Kp.degree(t), Kp.degree(V), "Pt_p deg", Ptp.degree(t), flush=True)

# 各 V 次系数 a_j(t)
for j in range(int(Kp.degree(V)) + 1):
    aj = Kp.coeff_monomial((0, j))
    ajp = sp.Poly(aj, t, domain=dom)
    print(f"V^{j}: deg_t={ajp.degree(t)} zero={ajp.is_zero}", flush=True)

# 检查 Pt_p 首项非零 & 不可约（复算 SDF）
asc = list(reversed([int(c) for c in Pt.all_coeffs()]))
f = mpmod.mmod(asc, p)
sdf = mpmod.distinct_degree(f, p)
print("Pt163 SDF:", [(k, len(g) - 1) for k, g in sdf], flush=True)
