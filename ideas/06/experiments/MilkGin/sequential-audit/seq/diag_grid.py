# -*- coding: utf-8 -*-
"""诊断：粗网格上 box_bound 与真实 E 的分布，找出超界区域。"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bnb_proto import box_bound, regret_upper, feasible_box
from eval_strategy import E_world

step = 0.1
centers = np.arange(step/2, 1, step)
high = []
for i in centers:
    for j in centers:
        for k in centers:
            L=(max(0,i-step/2),max(0,j-step/2),max(0,k-step/2))
            U=(min(1,i+step/2),min(1,j+step/2),min(1,k+step/2))
            if not feasible_box(L,U): continue
            b = box_bound(L,U)
            e = E_world((i,j,k), 0.6, 0.5)
            if b > 0.083 or e > 0.082:
                high.append((round(b,4), round(e,4), (round(i,2),round(j,2),round(k,2))))
for h in sorted(high, reverse=True)[:25]:
    print(h)
print("cells high:", len(high))
