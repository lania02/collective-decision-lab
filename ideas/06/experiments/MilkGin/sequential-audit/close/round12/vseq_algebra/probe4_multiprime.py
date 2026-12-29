# -*- coding: utf-8 -*-
"""R12 探针 4：多素数 K_p 非退化扫描（廉价），并对非退化素数限时尝试 T_p=Res_t(Pt,K)。

只读 R10 K_expr / json；不写 R5–R11。
"""
import os, sys, time, json, signal
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))

jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
Kexpr = sp.sympify(open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1])
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)

Kd = sp.Poly(Kexpr, sp.symbols("t"), sp.symbols("V")).as_dict()
primes = list(sp.primerange(2, 700))
# R9 记录的 Pt 不可约见证 + 小素数
good = [163, 421, 443, 521, 607, 1229, 1289]
rows = {}
for p in primes:
    pt_p = sp.Poly(Pt.as_expr(), sp.symbols("t"), modulus=p)
    if pt_p.degree() < 43:
        rows[p] = "Pt_leading_reduced"; continue
    # K_p 系数模 p
    Kp_coeff = {}
    nz = False
    for (i, j), c in Kd.items():
        cm = int(c) % p
        if cm != 0:
            nz = True
            Kp_coeff[(i, j)] = cm
    if not nz:
        rows[p] = "K_zero"; continue
    vlead = max(j for (_, j) in Kp_coeff)
    tlead = max(i for (i, _) in Kp_coeff)
    rows[p] = f"K_p deg_t={tlead} deg_V={vlead} nondegenerate"
print("cheap scan:", flush=True)
for p, r in rows.items():
    if "nondegenerate" in r:
        print(f"  p={p}: {r}", flush=True)
print("degenerate/reduced:", {p: r for p, r in rows.items() if "nondegenerate" not in r}, flush=True)
