# -*- coding: utf-8 -*-
"""精细优化对称策略参数 p,q（向量化，探测）。"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
from probe_lp2 import make_worlds

C = 0.2

def E_vec(R, p, q):
    r0, r1, r2 = R[:,0], R[:,1], R[:,2]
    accM = 1 - C*(r0+r1+r2)
    acc1 = 1-C+C*(r0-r1-r2)
    acc2 = 1-C+C*(r1-r0-r2)
    acc3 = 1-C+C*(r2-r0-r1)
    best = np.max(np.stack([accM,acc1,acc2,acc3]), axis=0)
    regM, reg1, reg2, reg3 = best-accM, best-acc1, best-acc2, best-acc3
    t1 = r0*(r0*reg1 + (1-r0)*(q*reg2+(1-q)*reg3))
    t2 = (1-r0)/2*(r1*reg2+(1-r1)*(p*regM+(1-p)*reg3)
                    + r2*reg3+(1-r2)*(p*regM+(1-p)*reg2))
    E1 = t1+t2
    t1 = r1*(r1*reg2 + (1-r1)*(q*reg1+(1-q)*reg3))
    t2 = (1-r1)/2*(r0*reg1+(1-r0)*(p*regM+(1-p)*reg3)
                    + r2*reg3+(1-r2)*(p*regM+(1-p)*reg1))
    E2 = t1+t2
    t1 = r2*(r2*reg3 + (1-r2)*(q*reg1+(1-q)*reg2))
    t2 = (1-r2)/2*(r0*reg1+(1-r0)*(p*regM+(1-p)*reg2)
                    + r1*reg2+(1-r1)*(p*regM+(1-p)*reg1))
    E3 = t1+t2
    return (E1+E2+E3)/3

R = make_worlds(0.02, 0.6)
rng = np.random.default_rng(3)
S = rng.random((300000,3))
ok = np.ones(len(S), bool)
for i in range(3):
    j,l = [k for k in range(3) if k!=i]
    ok &= (0.8+0.2*(S[:,i]-S[:,j]-S[:,l])) >= 0.6-1e-12
S = S[ok]
pool = np.vstack([R, S])
print("pool:", len(pool))

best = (1e9, None, None, None)
for p in np.linspace(0,1,41):
    for q in np.linspace(0,1,41):
        v = E_vec(pool, p, q).max()
        if v < best[0]:
            i = int(np.argmax(E_vec(pool,p,q)))
            best = (v, p, q, tuple(pool[i]))
print("coarse: v=%.8f p=%.3f q=%.3f at %s" % (best[0],best[1],best[2],tuple(round(x,4) for x in best[3])))

p0,q0 = best[1],best[2]
for p in np.linspace(max(0,p0-0.1),min(1,p0+0.1),21):
    for q in np.linspace(max(0,q0-0.1),min(1,q0+0.1),21):
        val = E_vec(pool,p,q)
        v = val.max()
        if v < best[0]:
            i=int(np.argmax(val)); best=(v,p,q,tuple(pool[i]))
print("fine:   v=%.8f p=%.4f q=%.4f at %s" % (best[0],best[1],best[2],tuple(round(x,4) for x in best[3])))

for p,q in [(0.6,0.5),(0.59,0.95),(0.5,0.5),(best[1],best[2])]:
    val=E_vec(pool,p,q); i=int(np.argmax(val))
    print(f"p={p} q={q} max={val[i]:.8f} at {tuple(round(x,4) for x in pool[i])}")
