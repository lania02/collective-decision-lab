# -*- coding: utf-8 -*-
"""R12 探针 5：限时尝试单素数 T_p=Res_t(Pt,K)，报告 deg_V 与 SDF 分组。

用法：python probe5_tp.py <p> [timebox_s]
只读 R10；不写 R5–R11。
"""
import os, sys, time, json
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod

p = int(sys.argv[1]) if len(sys.argv) > 1 else 421
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
Kexpr = sp.sympify(open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1])
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)

t0 = time.time()
dom = sp.GF(p)
Kpp = sp.Poly(Kexpr, sp.symbols("t"), sp.symbols("V"), domain=dom)
Pt_p = sp.Poly(Pt.as_expr(), sp.symbols("t"), sp.symbols("V"), domain=dom)
T = sp.resultant(Pt_p, Kpp, sp.symbols("t"))
Tp = sp.Poly(T, sp.symbols("V"), domain=dom)
if Tp.is_zero or Tp.degree(sp.symbols("V")) < 0:
    print(f"p={p} T_p degenerate (zero) {time.time()-t0:.1f}s", flush=True)
    sys.exit(0)
asc = list(reversed([int(c) % p for c in Tp.all_coeffs()]))
f = mpmod.mmod(asc, p)
sdf = mpmod.distinct_degree(f, p)
groups = [(k, len(g) - 1) for k, g in sdf]
print(f"p={p} T_V={Tp.degree(sp.symbols('V'))} SDF={groups} {time.time()-t0:.1f}s", flush=True)
