# -*- coding: utf-8 -*-
"""R13 V_seq(2) 最小多项式支线：提取 V-承载二元因子 f(t,V) 的整系数矩阵并落盘。"""
import json, os, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
AUD = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
R10 = os.path.join(AUD, "close", "round10", "vseq_algebra")
R12 = os.path.join(AUD, "close", "round12", "vseq_algebra")
T0 = time.time()

def mark(msg):
    print(f"[{time.time()-T0:6.1f}s] {msg}", flush=True)

t, V = sp.symbols("t V")
Ktxt = open(os.path.join(R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
mark("K parsed")
rows = []
f_expr = None
for g, m in sp.factor_list(Kexpr, domain=sp.QQ)[1]:
    gp = sp.Poly(g.as_expr(), t, V)
    rows.append({"deg_t": int(gp.degree(t)), "deg_V": int(gp.degree(V)), "mult": int(m)})
    if gp.degree(V) > 0:
        f_expr = g.as_expr()
rows.sort(key=lambda r: -r["deg_V"])
f_poly = sp.Poly(f_expr, t, V)
dt, dV = int(f_poly.degree(t)), int(f_poly.degree(V))
# coeffs_V[j] = list of integer coefficients of t^k, k=0..dt (ascending)
coeffs_V = []
for j in range(dV + 1):
    cj = []
    for k in range(dt + 1):
        c = sp.Poly(f_expr, t, V).coeff_monomial(t**k * V**j)
        cj.append(int(c))
    coeffs_V.append(cj)
mark(f"f factored: deg_t={dt}, deg_V={dV}, rows={rows}")

jr10 = json.load(open(os.path.join(R10, "vseq_r10.json"), encoding="utf-8"))
Pt = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]  # descending
out = {"deg_t": dt, "deg_V": dV, "coeffs_V_asc": coeffs_V,
       "Pt_desc": Pt, "f_rows": rows,
       "elapsed_s": round(time.time() - T0, 2)}
json.dump(out, open(os.path.join(HERE, "f_biv.json"), "w", encoding="utf-8"), ensure_ascii=False)
mark("wrote f_biv.json")