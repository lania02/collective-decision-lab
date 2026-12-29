# -*- coding: utf-8 -*-
"""R12 探针 1：K 的 V 承载因子 f 的 QQ(t)[V] 不可约性复算 + mod-p L_t 全 DDA 划分。

只读引用 R10 K_expr.txt / vseq_r10.json、R11 vfield.py；不写 R5–R11 文件。
"""
import os, sys, time, json
import sympy as sp
from sympy.polys.domains import QQ

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf

t, V = sp.symbols("t V")

t0 = time.time()
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
K = sp.Poly(Kexpr, t, V)
print(f"K deg_t={K.degree(t)} deg_V={K.degree(V)} bytes={len(Ktxt)} {time.time()-t0:.1f}s", flush=True)

# 1. QQ(t)[V] 因子表（R11 同款，快速）
t1 = time.time()
Ft = QQ.frac_field(t)
Pk = sp.Poly(Kexpr, V, domain=Ft)
ff = sp.factor_list(Pk.as_expr(), domain=Ft)
k_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff[1]]
print(f"QQ(t)[V] factors={k_factors} {time.time()-t1:.1f}s", flush=True)

# 2. QQ 二元因子表（取 V 承载因子 f；R10 记录 114.8s，有界等待）
t1 = time.time()
ffqq = sp.factor_list(Kexpr, domain=sp.QQ)
rows = []
f_expr = None
for g, m in ffqq[1]:
    gp = sp.Poly(g.as_expr(), t, V)
    rows.append({"deg_t": int(gp.degree(t)), "deg_V": int(gp.degree(V)), "mult": int(m)})
    if gp.degree(V) > 0:
        f_expr = g
rows.sort(key=lambda r: -r["deg_V"])
print(f"QQ bivariate factors={[(r['deg_t'], r['deg_V'], r['mult']) for r in rows]} {time.time()-t1:.1f}s", flush=True)
f_poly = sp.Poly(f_expr, t, V)
print(f"f deg_t={f_poly.degree(t)} deg_V={f_poly.degree(V)} bytes={len(str(f_expr))}", flush=True)

# 3. f 在 QQ(t)[V] 上单独再分解一次（确认 f 本身不可约）
Pf = sp.Poly(f_expr, V, domain=Ft)
ff_f = sp.factor_list(Pf.as_expr(), domain=Ft)
f_factors = [(int(sp.Poly(g.as_expr(), V).degree()), int(m)) for g, m in ff_f[1]]
print(f"f/QQ(t)[V] factors={f_factors}", flush=True)

# 4. mod p：L_t 上 K_p 全 DDA 划分
p = 163
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, t, domain=sp.QQ)
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

def poly_to_lv(Poly, ext):
    d = Poly.as_dict()
    lv = []
    for j in range(max(jj for (_, jj) in d) + 1):
        ci = {i: c for (i, jj), c in d.items() if jj == j}
        asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
        lv.append(ext.reduce(mpmod.mmod(asc, p)))
    return lv

t1 = time.time()
Klv = poly_to_lv(K, ext_t)
print(f"K_p in L_t[V] deg_V={vf.pdeg(Klv)} {time.time()-t1:.1f}s", flush=True)
t1 = time.time()
dda = vf.dda(Klv, ext_t, max_k=6)
print(f"L_t DDA cumulative h_r={[(r, d) for r, d in dda]} {time.time()-t1:.1f}s", flush=True)

# h1 线性因子：gcd(K, V^q - V)，再 Cz 拆分到线性
cur = [[0], [1]]
for _ in range(ext_t.deg):
    cur = vf.pfrob(cur, Klv, ext_t)
h1 = vf.pgcd(Klv, vf.psub(cur, [[0], [1]], ext_t), ext_t)
print(f"h1 deg={vf.pdeg(h1)}", flush=True)
parts = vf.cz_split_L(h1, ext_t)
print(f"linear roots: {[vf.pdeg(x) for x in parts]}", flush=True)

# 数值求值：vi 在 t* 实根处 Horner，对比 V_acc
import mpmath as mp
mp.mp.dps = 120
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
t_star = mp.mpf(jr10["kkt_hp"]["t"])

def eval_el(el, x):
    r = mp.mpf(0)
    for c in reversed(el):
        r = r * x + mp.mpf(int(c))
    return r

for i, fct in enumerate(parts):
    vi = ext_t.mul(fct[0], [p - 1])  # -fct[0]
    val = eval_el(vi, t_star)
    print(f"v{i+1}(t*)={mp.nstr(val, 15)}  |diff V_acc|={mp.nstr(abs(val - V_acc), 4)}", flush=True)
