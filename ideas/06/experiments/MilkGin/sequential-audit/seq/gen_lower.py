# -*- coding: utf-8 -*-
"""生成下界证书数据：精确归纳 L，并打印最优策略结构（探测）。"""
import os, sys, json
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seq_core import backward_induction

# A 群: (h,l,l) 排列 h=69/80 l=23/80；B 群: (m,n,m) 排列 m=24/80 n=70/80；C: q=5/80
worlds = [
    ("69/80","23/80","23/80"), ("23/80","69/80","23/80"), ("23/80","23/80","69/80"),
    ("24/80","70/80","24/80"), ("70/80","24/80","24/80"), ("24/80","24/80","70/80"),
    ("5/80","5/80","5/80"),
]
wa, wb, wg = F(129,787), F(104,787), F(88,787)
weights = [wa]*3 + [wb]*3 + [wg]
assert sum(weights) == 1

worlds_exact = [[F(x) for x in w] for w in worlds]
res = backward_induction(worlds_exact, weights)
L = res['L']
print("L =", L, "=", float(L))
print("decimal 8:", f"{float(L):.8f}")
print("root_best:", res['root_best'])
print("node_best:", res['node_best'])
print("leaf_best:", res['leaf_best'])
# 校验世界可行域
for w in worlds_exact:
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        acc = 1-F(1,5)+F(1,5)*(w[i]-w[j]-w[l])
        assert acc >= F(3,5), (w, i, acc)
print("all worlds feasible in D")
