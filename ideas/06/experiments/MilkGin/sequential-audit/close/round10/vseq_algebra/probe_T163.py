# -*- coding: utf-8 -*-
"""R10 探针：分解 T mod 163，核对因子次数构成（43/172 组的实际乘积次数）。"""
import os, sys, json
_HERE = os.path.dirname(os.path.abspath(__file__))
_EXP = os.path.dirname(os.path.dirname(os.path.dirname(_HERE)))
sys.path.insert(0, os.path.join(_EXP, "close", "minpoly"))
import modpoly as mpmod

p = 163
desc = [int(x) for x in open(os.path.join(_HERE, "T_p163_coeffs_desc.txt"), encoding="utf-8").read().split()]
asc = list(reversed(desc))
f = mpmod.mmod(asc, p)
print("T163 degree", len(f)-1)
sf = mpmod.squarefree_part(f, p)
print("squarefree degree", len(sf)-1, "squarefree:", len(sf)-1 == len(f)-1)
sdf = mpmod.distinct_degree(f, p)
for k, g in sdf:
    g = mpmod.mmod(g, p)
    parts = mpmod.cz_split(g, p, k)
    print(f"group k={k} product_deg={len(g)-1} split={[len(q)-1 for q in parts]} n={len(parts)}")
