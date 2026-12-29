"""Exact Fraction search over dual worlds/weights for best lower bound L."""
from fractions import Fraction
import itertools, sys

C = Fraction(1,5)
F3 = Fraction(3,5)

def accs(r):
    r1,r2,r3 = r
    return [1-C*(r1+r2+r3),
            1-C+C*(r1-r2-r3),
            1-C+C*(r2-r1-r3),
            1-C+C*(r3-r1-r2)]
def regret(r):
    a=accs(r); m=max(a); return [m-x for x in a]
def feasible(r):
    r1,r2,r3=r
    if any(x<0 or x>1 for x in r): return False
    return min(accs(r)[1:]) >= F3

def outP(r,d):
    k,l=d
    if k==l:
        return [(1-r[k])**2, 2*r[k]*(1-r[k]), r[k]**2]
    return [(1-r[k])*(1-r[l]), (1-r[k])*r[l], r[k]*(1-r[l]), r[k]*r[l]]

designs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]

def L_exact(worlds, lam):
    """min over designs, deterministic rules of weighted regret."""
    regs=[regret(w) for w in worlds]
    best=None; bestinfo=None
    for d in designs:
        nout=3 if d[0]==d[1] else 4
        Ps=[outP(w,d) for w in worlds]
        for rule in itertools.product(range(4),repeat=nout):
            ev=Fraction(0)
            for w in range(len(worlds)):
                e=sum(Ps[w][o]*regs[w][rule[o]] for o in range(nout))
                ev+=lam[w]*e
            if best is None or ev<best:
                best=ev; bestinfo=(d,rule)
    return best,bestinfo

best_overall=None
for pk in range(28,34):           # p = k/80 ~ 0.35-0.425
    p=Fraction(pk,80)
    for qk in range(0,4):         # q = k/80
        q=Fraction(qk,80)
        worlds=[(1,p,p),(p,1,p),(p,p,1),(q,q,q)]
        if not all(feasible(w) for w in worlds): continue
        for w4k in range(20,28):  # w4 = k/250 ~0.08-0.112? try
            w4=Fraction(w4k,250)
            w=(1-w4)/3
            lam=[w,w,w,w4]
            L,info=L_exact(worlds,lam)
            if best_overall is None or L>best_overall[0]:
                best_overall=(L,worlds,lam,info)
                print(f"NEW p={float(p):.4f} q={float(q):.4f} w4={float(w4):.4f} L={float(L):.6f} Lfrac={L} design={info[0]}")

L,worlds,lam,info=best_overall
print("\nBEST L =", L, "=", float(L))
print("worlds:", worlds)
print("lam:", [str(x) for x in lam])
print("rule:", info)
