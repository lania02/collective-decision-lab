# -*- coding: utf-8 -*-
"""尝试 sympy solve 显式解 KKT 系统；记录是否可行、返回形式与次数。"""
import os, sys, time
import sympy as sp

_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, _EXP)
from kkt_system import (EQ, SYMS, E0A, E3B, xA, t, s, m, n, lam)

t0 = time.time()
print("尝试 sp.solve（完整 6 未知量系统）...")
try:
    sol = sp.solve(EQ, SYMS, dict=True)
    print("solve 返回解个数:", len(sol), "用时", round(time.time()-t0, 1), "s")
    for r in sol[:5]:
        print("  ", {k.name: sp.simplify(v) for k, v in r.items()})
except Exception as e:
    print("solve 异常:", type(e).__name__, e, "用时", round(time.time()-t0, 1), "s")

# 单世界 B 假设：λ=0，外方程 eB_m=0, eB_nw=0；内 gB_t=gB_s=0
print("\n尝试单世界 B（λ=0）4 未知量 t,s,m,n ...")
from kkt_system import eB_m, eB_nw, gB_t, gB_s
t0 = time.time()
try:
    solB = sp.solve([gB_t, gB_s, eB_m, eB_nw], [t, s, m, n], dict=True)
    print("返回解个数:", len(solB), "用时", round(time.time()-t0, 1), "s")
    for r in solB[:5]:
        print("  ", {k.name: sp.simplify(v) for k, v in r.items()})
except Exception as e:
    print("异常:", type(e).__name__, e, "用时", round(time.time()-t0, 1), "s")
