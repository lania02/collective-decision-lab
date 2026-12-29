# -*- coding: utf-8 -*-
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bnb_proto import box_bound, regret_upper, bnb
import numpy as np

L=(0,0,0); U=(1,1,1)
print("regret upper root:", regret_upper(L,U))
print("box bound root:", box_bound(L,U))

# 找最坏盒子：跑 B&B 记录最大 bound 的盒子
stack=[((0,0,0),(1,1,1))]; worst=[]
while stack:
    L,U=stack.pop(); b=box_bound(L,U); worst.append((b,L,U))
    if max(U[k]-L[k] for k in range(3))<1e-3: continue
    ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
    L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
    stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
worst.sort(reverse=True)
for b,L,U in worst[:5]:
    print(round(b,4), L, U, "reg=", [round(x,3) for x in regret_upper(L,U)])
