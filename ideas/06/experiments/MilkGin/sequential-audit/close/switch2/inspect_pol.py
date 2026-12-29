# -*- coding: utf-8 -*-
"""Extract LP policy params: static 10-vector; seq reduced to (m, n) family."""
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from diag import solve_static, solve_seq
import cutplane_seq as cp

if __name__ == "__main__":
    for kraw in sys.argv[1:]:
        k = float(kraw)
        ls, ss, x, Ws, lams = solve_static(k)
        lq, sq, z, Wq, lamq = solve_seq(k)
        print(f"=== kappa={k} Fs∈[{ls:.5f},{ss:.5f}] Fq∈[{lq:.5f},{sq:.5f}]")
        names = "a b cc d e f g y p q".split()
        print("  static x:", {n: round(float(v), 4) for n, v in zip(names, x)})
        Z3 = z[1 + cp.N1 + cp.N2:-1].reshape(3, 2, 3, 2, 4)
        ms, ns = [], []
        for i in range(3):
            j, l = [k for k in range(3) if k != i]
            s2 = Z3[i, 1, i, 0, :]
            ms.append(s2[0])  # MAJ weight in S2
            s4 = Z3[i, 0, j, 0, :]
            ns.append(s4[0])  # MAJ weight in S4
            print(f"  i={i} S2(x1=1,x2=0)={np.round(s2,3)}  S4(x1=0,x2=0,c2={j})={np.round(s4,3)}")
        print(f"  m(avg S2 MAJ)={float(np.mean(ms)):.4f}  n(avg S4 MAJ)={float(np.mean(ns)):.4f}")
