# -*- coding: utf-8 -*-
"""R12 探针 2：T163 43 组两支与 L_t 线性根的精确 F_p 归属（Frobenius 轨道极小多项式）。

只读 R10 落盘系数；不写 R5–R11 文件。
"""
import os, sys, time, json
import mpmath as mp
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
_R10 = os.path.join(_EXP, "close", "round10", "vseq_algebra")
_R11 = os.path.join(_EXP, "close", "round11", "vseq_algebra")
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
sys.path.insert(0, _R11)
import modpoly as mpmod
import vfield as vf

p = 163
jr10 = json.load(open(os.path.join(_R10, "vseq_r10.json"), encoding="utf-8"))
Ktxt = open(os.path.join(_R10, "K_expr.txt"), encoding="utf-8").read().splitlines()[1]
Kexpr = sp.sympify(Ktxt)
ct = [int(c) for c in jr10["audit"]["t"]["coeffs_desc"]]
Pt = sp.Poly.from_list(ct, sp.symbols("t"), domain=sp.QQ)
ext_t = vf.ExtF(list(reversed([int(c) for c in Pt.all_coeffs()])), p)

def poly_to_lv(Poly, ext):
    d = Poly.as_dict()
    lv = []
    for j in range(max(jj for (_, jj) in d) + 1):
        ci = {i: c for (i, jj), c in d.items() if jj == j}
        asc = [int(ci.get(i, 0)) for i in range(max(ci) + 1)] if ci else [0]
        lv.append(ext.reduce(mpmod.mmod(asc, p)))
    return lv

Klv = poly_to_lv(sp.Poly(Kexpr, sp.symbols("t"), sp.symbols("V")), ext_t)

cur = [[0], [1]]
for _ in range(ext_t.deg):
    cur = vf.pfrob(cur, Klv, ext_t)
h1 = vf.pgcd(Klv, vf.psub(cur, [[0], [1]], ext_t), ext_t)
parts = vf.cz_split_L(h1, ext_t)
print("linear factors:", [(vf.pdeg(x), x[-1]) for x in parts], flush=True)

roots = []
for fct in parts:
    a = fct[-1]; b = fct[0]
    if len(fct) == 1:
        continue
    inv_a = ext_t.inv(a)
    vi = ext_t.mul(ext_t.mul(b, [p - 1]), inv_a)
    roots.append(vi)
print(f"{len(roots)} roots", flush=True)

# Frobenius 轨道极小多项式
def orbit_minpoly(v, ext):
    w = v
    poly = [[1]]
    for j in range(ext.deg):
        # poly *= (V - w)
        new = vf.pmul([[0], [1]], poly, ext)
        # w * poly
        sub = vf.pmul([w], poly, ext)
        poly = vf.psub(new, sub, ext)
        w = ext.frob(w)
    return poly

t0 = time.time()
orbit_polys = []
for i, vi in enumerate(roots):
    g = orbit_minpoly(vi, ext_t)
    orbit_polys.append(g)
    const = [len(c) == 1 for c in g]
    print(f"orbit v{i+1} deg={vf.pdeg(g)} all_coeff_in_Fp={all(const)} {time.time()-t0:.1f}s", flush=True)

# T163 43 组拆分
desc = [int(x) for x in open(os.path.join(_R10, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
fT = mpmod.mmod(list(reversed(desc)), p)
sdf = mpmod.distinct_degree(fT, p)
f43 = [g for k, g in sdf if k == 43][0]
qs = mpmod.cz_split(f43, p, 43)
print("43-group split:", [len(q) - 1 for q in qs], flush=True)

# q_j 抬到 L_t[V]
def lift_qq(q):
    return [[c] for c in q]

for i, g in enumerate(orbit_polys):
    for j, q in enumerate(qs):
        gl = lift_qq(q)
        gg = vf.pgcd(g, gl, ext_t)
        print(f"gcd(orbit v{i+1}, q{j+1}) deg={vf.pdeg(gg)}", flush=True)

# 数值求值留痕
mp.mp.dps = 120
V_acc = mp.mpf(jr10["kkt_hp"]["V_acc"])
t_star = mp.mpf(jr10["kkt_hp"]["t"])
def eval_el(el, x):
    r = mp.mpf(0)
    for c in reversed(el):
        r = r * x + mp.mpf(int(c))
    return r
for i, vi in enumerate(roots):
    val = eval_el(vi, t_star)
    print(f"v{i+1}(t*)={mp.nstr(val, 15)} |diff|={mp.nstr(abs(val - V_acc), 4)}", flush=True)
