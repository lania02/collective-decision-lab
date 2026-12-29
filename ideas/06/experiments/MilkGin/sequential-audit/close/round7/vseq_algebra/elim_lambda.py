# -*- coding: utf-8 -*-
"""消去 λ：F_m,F_n 线性于 λ；显式解 λ 代入 F_n，记录剩余方程次数。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (gA_x, gB_t, gB_s, F_m, F_n, F_V,
                        eA_m, eA_nw, eB_m, eB_nw, xA, t, s, m, n, lam)

# λ = eB_m/(eB_m - eA_m)
lam_sol = sp.solve(F_m, lam)[0]
print("λ =", sp.simplify(lam_sol))
Fn_sub = sp.simplify(F_n.subs(lam, lam_sol))
# 去分母
den, _ = sp.fraction(sp.together(Fn_sub))
print("\nF_n 去分母分子 =", sp.factor(den))
for q in (xA, t, s, m, n):
    print(f"  deg {q.name}:", sp.Poly(den, xA, t, s, m, n).degree(q))

# F_V 在代入 m,n 有理式后（来自 elim_try 的 gA_x,gB_t 反解）
print("\n内/外方程对参数线性；剩余未知量 xA,t,s 三个，方程 gB_s(一致性), F_n-sub, F_V。")
print("静态对照：闭式 L(u,q) 为有理函数，驻点 P,Q 为二元多项式；顺序侧未找到同类有理闭式。")
