# -*- coding: utf-8 -*-
"""Complete mod-p factorization of R1; list irreducible factors per prime."""
import json, os
from modpoly import mmod, distinct_degree, cz_split, mdivmod, trim

HERE = os.path.dirname(os.path.abspath(__file__))
R1 = json.load(open(os.path.join(HERE, "R_residual.json")))["coeffs_low_to_high"]

for p in (65521, 65519, 32749):
    f = mmod(R1, p)
    sdf = distinct_degree(f, p)
    allf = []
    for k, prod in sdf:
        facs = cz_split(prod, p, k)
        allf.extend(facs)
    print(f"p={p}: {len(allf)} factors, degrees {[len(x)-1 for x in allf]}")
    for x in allf:
        print("   ", x)
