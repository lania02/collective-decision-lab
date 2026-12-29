import os as _os
_ROOT = _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))  # experiment root of this file
# -*- coding: utf-8 -*-
"""Symmetrize LP z over S3 permutations, decode, and evaluate sup."""
import numpy as np, itertools, sys
sys.path.insert(0, _os.path.join(_ROOT, "seq"))
import cutplane_seq as cp

z = np.load(_os.path.join(_ROOT, "seq", "cutplane_z.npy"))
N1, N2, N3 = 3, 18, 144
NV = cp.NV
z1 = z[1:4].copy()
z2 = z[1+N1:1+N1+N2].reshape(3,2,3).copy()   # (c1,x1,c2)
Z3 = z[1+N1+N2:1+N1+N2+N3].reshape(3,2,3,2,4).copy()

z1s = np.zeros(3); z2s = np.zeros((3,2,3)); Z3s = np.zeros((3,2,3,2,4))
acc1 = []; acc2 = []; acc3 = []
for perm in itertools.permutations(range(3)):
    # relabel classes: new label a corresponds to old label perm[a]
    p1 = np.zeros(3); p2 = np.zeros((3,2,3)); p3 = np.zeros((3,2,3,2,4))
    for c1 in range(3):
        p1[perm[c1]] = z1[c1]
        for x1 in range(2):
            for c2 in range(3):
                p2[perm[c1], x1, perm[c2]] = z2[c1,x1,c2]
                for x2 in range(2):
                    for a in range(4):
                        na = 0 if a==0 else 1+perm[a-1]
                        p3[perm[c1],x1,perm[c2],x2,na] += Z3[c1,x1,c2,x2,a]
    acc1.append(p1); acc2.append(p2); acc3.append(p3)
z1s = np.mean(acc1,0); z2s = np.mean(acc2,0); Z3s = np.mean(acc3,0)
print("z1", z1s)
print("z2 (c1=0):", z2s[0])
for x1 in range(2):
    for c2 in range(3):
        for x2 in range(2):
            print("x1",x1,"c2",c2,"x2",x2, Z3s[0,x1,c2,x2])
np.set_printoptions(precision=5, suppress=True)
for x1 in range(2):
    for c2 in range(3):
        for x2 in range(2):
            w = Z3s[0,x1,c2,x2]; s = w.sum()
            if s > 1e-12: print(" cond x1",x1,"c2",c2,"x2",x2, w/s, "mass", s)

# evaluate sup
zbar = z.copy(); zbar[1:4]=z1s; zbar[1+N1:1+N1+N2]=z2s.ravel(); zbar[1+N1+N2:1+N1+N2+N3]=Z3s.ravel()
G = cp.grid_all(61)
vals = cp.batch_E(zbar, G)
print("sup grid61:", vals.max(), "at", G[vals.argmax()])
print("E at LP value:", zbar[-1])