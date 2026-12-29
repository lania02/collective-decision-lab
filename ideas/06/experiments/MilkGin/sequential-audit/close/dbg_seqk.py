import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
import sys, numpy as np
sys.path.insert(0, _os.path.join(_ROOT, "close"))
import scan_kappa as sk, cutplane_seq as cp
np.set_printoptions(precision=5, suppress=True)
for k in [1.52, 1.60, 1.66]:
    t,s,z = sk.solve_seq(k, N=55, NW=22, iters=30)
    G = sk.grid_k(120, k)
    v = cp.batch_E(z, G)
    print("kappa",k,"t",t,"s",s,"fine-grid sup", v.max(), "at", G[v.argmax()])
    N1,N2=3,18
    Z3 = z[1+N1+N2:1+N1+N2+144].reshape(3,2,3,2,4)
    for x1 in range(2):
        for c2 in range(3):
            for x2 in range(2):
                w = Z3[0,x1,c2,x2]; ssum=w.sum()
                if ssum>1e-9: print("  x1",x1,"c2",c2,"x2",x2, (w/ssum).round(4))
    print("  z1", z[1:4], " z2[0]", z[4:22].reshape(3,2,3)[0].round(4))
