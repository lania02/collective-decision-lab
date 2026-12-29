"""Scan candidate dual worlds/weights; L = min_policy weighted regret (float sanity)."""
import numpy as np, itertools

C=0.2
def accs(r):
    r1,r2,r3=r
    return np.array([1-C*(r1+r2+r3),1-C+C*(r1-r2-r3),1-C+C*(r2-r1-r3),1-C+C*(r3-r1-r2)])
def regret(r):
    a=accs(r); return a.max()-a
def feasible(r,tol=1e-12):
    r1,r2,r3=r
    if any(x<-tol or x>1+tol for x in r): return False
    return min(1-C+C*(r1-r2-r3),1-C+C*(r2-r1-r3),1-C+C*(r3-r1-r2))>=3/5-tol
def outP(r,d):
    k,l=d
    if k==l: return [(1-r[k])**2,2*r[k]*(1-r[k]),r[k]**2]
    return [(1-r[k])*(1-r[l]),(1-r[k])*r[l],r[k]*(1-r[l]),r[k]*r[l]]
designs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]

def L_val(worlds, lam):
    worst=1e9; info=None
    for d in designs:
        nout=3 if d[0]==d[1] else 4
        regs=[regret(w) for w in worlds]; Ps=[outP(w,d) for w in worlds]
        for rule in itertools.product(range(4),repeat=nout):
            ev=0
            for w in range(4):
                e=sum(Ps[w][o]*regs[w][rule[o]] for o in range(nout))
                ev+=lam[w]*e
            if ev<worst: worst=ev; info=(d,rule)
    return worst,info

for p in [0.375,0.3875,0.39,0.3939,0.4,0.405]:
    for q in [0.0,0.0125,0.02,0.025,0.03]:
        worlds=[(1,p,p),(p,1,p),(p,p,1),(q,q,q)]
        if not all(feasible(w) for w in worlds): continue
        for w4 in [0.10,0.116,0.13]:
            w=(1-w4)/3
            lam=[w,w,w,w4]
            val,info=L_val(worlds,lam)
            print(f"p={p:.4f} q={q:.3f} w4={w4:.3f} L={val:.5f} bestdesign={info[0]}")
