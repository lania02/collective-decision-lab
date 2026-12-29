# -*- coding: utf-8 -*-
"""R7：3 参顺序族在 κ=2 的 KKT 驻点方程组（sympy 符号，F 单位口径）。

最优策略（stat_cert3 数值）：v=1-n-w=0 边界 ⇒ w=1-n；活跃世界两条对称 strata：
  A: r=(x,x,x)，chamber 0（MAJ）；
  B: r=(t,t,s)，chamber 3（J3；p2/p3 为 S3 置换）。

未知量：x, t, s, m, n, λ（λ 为 A 世界对偶权重，1−λ 为 B 世界）。
方程：
  内 A: dE0A/dx = 0
  内 B: dE3B/dt = 0, dE3B/ds = 0
  外 m: λ eA_m + (1−λ) eB_m = 0
  外 n (w=1−n): λ(eA_n−eA_w) + (1−λ)(eB_n−eB_w) = 0
  值:   E0A(x) = E3B(t,s)
V = E0A = E3B。
"""
import os, sys
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from explore_epoly import Es, x, y, z, m, n, w

xA, t, s, lam = sp.symbols("xA t s lam")

# ---- 代入 w=1-n（v=0 边界）----
def slv(E):
    return sp.expand(E.subs({w: 1 - n}))

E0 = slv(Es[0])
E3 = slv(Es[3])

# stratum A: diagonal (xA,xA,xA)
E0A = sp.expand(E0.subs({x: xA, y: xA, z: xA}))
# stratum B: (t,t,s)
E3B = sp.expand(E3.subs({x: t, y: t, z: s}))

# 内梯度
gA_x = sp.expand(sp.diff(E0A, xA))
gB_t = sp.expand(sp.diff(E3B, t))
gB_s = sp.expand(sp.diff(E3B, s))

# 外参数梯度（w=1-n 后，对 n 的全导 = E_n − E_w）
def dpar(E, q):
    return sp.expand(sp.diff(E, q))

eA_m, eA_n, eA_w = dpar(E0A, m), dpar(E0A, n), dpar(E0A, w)
eB_m, eB_n, eB_w = dpar(E3B, m), dpar(E3B, n), dpar(E3B, w)
eA_nw = sp.expand(eA_n - eA_w)
eB_nw = sp.expand(eB_n - eB_w)

# 外方程
F_m = sp.expand(lam * eA_m + (1 - lam) * eB_m)
F_n = sp.expand(lam * eA_nw + (1 - lam) * eB_nw)
F_V = sp.expand(E0A - E3B)

SYMS = [xA, t, s, m, n, lam]
EQ = [gA_x, gB_t, gB_s, F_m, F_n, F_V]

if __name__ == "__main__":
    print("=== E0A(x,m,n) ===")
    print(E0A)
    print("\n=== E3B(t,s,m,n) ===")
    print(E3B)
    print("\n=== inner gA_x ===", gA_x)
    print("=== inner gB_t ===", gB_t)
    print("=== inner gB_s ===", gB_s)
    print("\n=== eA_m ===", eA_m)
    print("=== eA_nw ===", eA_nw)
    print("=== eB_m ===", eB_m)
    print("=== eB_nw ===", eB_nw)
    print("\n=== F_m ===", F_m)
    print("=== F_n ===", F_n)
    print("=== F_V ===", F_V)
    for name, E in (("E0A", E0A), ("E3B", E3B)):
        P = sp.Poly(E, *SYMS)
        print(name, "degrees:", {q.name: P.degree(q) for q in SYMS})
