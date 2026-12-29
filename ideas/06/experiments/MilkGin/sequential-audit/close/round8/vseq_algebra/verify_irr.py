# -*- coding: utf-8 -*-
"""R8：对 43 次候选多项式扫描素数，找模 p 不可约（单次数 43）佐证。"""
import os, sys, json
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..",
                                "..", "minpoly"))
import modpoly as mpmod

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "vseq_r8.json")))
for var in ("t", "s"):
    coeffs = [int(c) for c in d["irreducible_check"][var]["coeffs_desc"]]
    print(f"\n=== {var} 43-poly ===")
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61,
              67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131):
        try:
            f = mpmod.mmod(list(reversed(coeffs)), p)
            if len(f) - 1 < 43:
                print(f"  p={p}: 首项被约化")
                continue
            sdf = mpmod.distinct_degree(f, p)
            degs = [k for k, _ in sdf]
            flag = "  <<< irreducible mod p" if degs == [43] else ""
            print(f"  p={p:3d} partition={degs}{flag}")
        except Exception as e:
            print(f"  p={p}: err {e}")
