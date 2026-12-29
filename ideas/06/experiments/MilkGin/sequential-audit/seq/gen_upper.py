# -*- coding: utf-8 -*-
"""float B&B：确定上界目标对应的盒子数与叶子最大包裹值（探测）。"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bnb3 import box_bound, feasible

def bnb(target, min_side=1/512, cap=2_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; bad=0; leaves=0
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U); n+=1; worst=max(worst,b)
        if b<=target:
            leaves+=1; continue
        if max(U[k]-L[k] for k in range(3))<=min_side:
            bad+=1; continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    return worst,n,bad,leaves

for t in [0.087,0.086,0.0855,0.085]:
    t0=time.time(); w,n,bad,leaves=bnb(t)
    print(f"target={t:.5f} boxes={n} leaves={leaves} unresolved={bad} leafWorst={w:.6f} t={time.time()-t0:.1f}s", flush=True)
