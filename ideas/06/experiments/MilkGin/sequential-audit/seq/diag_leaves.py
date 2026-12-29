# -*- coding: utf-8 -*-
"""诊断：收集 B&B 中接近上界的叶子盒子，对比包裹值与中心真实 E。"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bnb3 import box_bound, feasible
from eval_strategy import E_world

def collect(target=0.086):
    stack=[((0,0,0),(1,1,1))]; leaves=[]
    while stack:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U)
        if b<=target:
            c=tuple((L[k]+U[k])/2 for k in range(3))
            leaves.append((b,c))
            continue
        if max(U[k]-L[k] for k in range(3))<2e-3:
            leaves.append((b,tuple((L[k]+U[k])/2 for k in range(3)))); continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    leaves.sort(reverse=True)
    return leaves

leaves=collect()
print("n leaves:", len(leaves))
for b,c in leaves[:12]:
    e=E_world(c,0.6,0.5)
    print(f"bound={b:.5f} centerE={e:.5f} loose={b-e:.5f} c={tuple(round(x,3) for x in c)}")
