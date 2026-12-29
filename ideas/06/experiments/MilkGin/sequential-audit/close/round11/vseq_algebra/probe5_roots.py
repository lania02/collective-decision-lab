# -*- coding: utf-8 -*-
"""R11 探针 5：提取 K_p 在 L_t 上的线性因子根 v_i ∈ L_t，数值求值对比 V_acc。"""
import os, sys, time, json
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _HERE)
import modpoly as mpmod
import vfield as vf

t, V = sp.symbols("t V")
mp.mp.dps = 120
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
t_star = mp.mpf(jr10["kkt_hp"]["t"])
s_star = mp.mpf(jr10["kkt_hp"]["s"])

ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
K = sp.Poly(sp.sympify(Ktxt), t, V)
d = K.as_dict()

p = 163
ext = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)
Klv = []
for j in range(max(j for (i, j) in d) + 1):
    ci = {i: c for (i, jj), c in d.items() if jj == j}
    asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
    Klv.append(ext.reduce(mpmod.mmod(asc, p)))

t0 = time.time()
cur = [[0], [1]]
for _ in range(ext.deg):
    cur = vf.pfrob(cur, Klv, ext)
h1 = vf.pgcd(Klv, vf.psub(cur, [[0], [1]], ext), ext)
print("h1 deg", vf.pdeg(h1), f"{time.time()-t0:.1f}s", flush=True)

parts = vf.cz_split_L(h1, ext)
print("linear factors:", [vf.pdeg(x) for x in parts], flush=True)

def eval_element(el, x):
    r = mp.mpf(0)
    for c in reversed(el):
        r = r * x + mp.mpf(int(c))
    return r

for i, fct in enumerate(parts):
    vi = ext.mul(fct[0], [p - 1])  # -fct[0]
    val = eval_element(vi, t_star)
    print(f"v{i+1}(t*)={mp.nstr(val, 15)}  |diff V_acc|={mp.nstr(abs(val-V_acc),4)}", flush=True)
