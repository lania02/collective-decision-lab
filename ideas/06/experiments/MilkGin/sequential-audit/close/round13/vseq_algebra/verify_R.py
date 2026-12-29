# -*- coding: utf-8 -*-
"""R13 严格验证：R(t) 满足 f(t,R(t)) ≡ 0 (mod Pt(t))（QQ 精确符号）。"""
import os, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
t, V = sp.symbols("t V")
D = json.load(open(os.path.join(HERE, "f_biv.json"), encoding="utf-8"))
Rj = json.load(open(os.path.join(HERE, "R_hensel.json"), encoding="utf-8"))
R = Rj["R"]
Pt = sp.Poly.from_list([int(c) for c in D["Pt_desc"]], t, domain=sp.QQ)
Rpoly = sp.Poly(sum(sp.Rational(a, b) * t**i for i, (a, b) in enumerate(R)), t, domain=sp.QQ)
Fs = [sp.Poly.from_list(list(reversed([int(c) for c in row])), t, domain=sp.QQ) for row in D["coeffs_V_asc"]]
T0 = time.time()
res = sp.Poly(0, t, domain=sp.QQ)
for j in range(len(Fs) - 1, -1, -1):
    res = res * Rpoly + Fs[j]
    res = res.rem(Pt)
    print(f"[{time.time()-T0:6.1f}s] after V^{j}: deg={res.degree()} zero={res.is_zero}", flush=True)
print("f(t,R(t)) mod Pt is zero:", res.is_zero, "time", round(time.time() - T0, 2))
json.dump({"is_zero": bool(res.is_zero), "elapsed_s": round(time.time() - T0, 2)},
          open(os.path.join(HERE, "verify_R.json"), "w", encoding="utf-8"))