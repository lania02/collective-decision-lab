# -*- coding: utf-8 -*-
"""R7 消元尝试：按 minpoly 流程逐步 resultant，记录次数与失败点。

系统（kkt_system.py）：未知 xA,t,s,m,n,lam；内 3 式线性于 m,n；外 2 式含 lam；值 1 式。
"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (E0A, E3B, gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        xA, t, s, m, n, lam)

t0 = time.time()

# 1) 内梯度对 m,n 线性：抽系数
def lin_coeffs(eq, params):
    P = sp.Poly(eq, *params)
    return [P.coeff(p) for p in params], P.constant()

# 用 gA_x, gB_t 解 m,n（线性 2x2）；gB_s 作一致性校验
eqs_mn = [gA_x, gB_t]
def cm(e, p):
    return sp.Poly(e, m, n).coeff_monomial(p)
A = sp.Matrix([[cm(e, p) for p in (m, n)] for e in eqs_mn])
b = sp.Matrix([-sp.Poly(e, m, n).coeff_monomial(1) for e in eqs_mn])
print("A=", A)
print("b=", b)
det = A.det()
print("det(A)=", sp.factor(det))
mn = A.inv() * b
m_sol = sp.simplify(mn[0])
n_sol = sp.simplify(mn[1])
print("m_sol=", m_sol)
print("n_sol=", n_sol)
print("elapsed", round(time.time()-t0, 1), "s")

# 代入 gB_s（一致性）
gBs_sub = sp.simplify(gB_s.subs({m: m_sol, n: n_sol}))
print("\ngB_s after sub m,n =", sp.factor(gBs_sub))
print("deg xA/t/s:", sp.Poly(gBs_sub, xA, t, s).degree(xA),
      sp.Poly(gBs_sub, xA, t, s).degree(t), sp.Poly(gBs_sub, xA, t, s).degree(s))
