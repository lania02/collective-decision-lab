"""Debug canonical symmetric policy: locate worst world and breakdown."""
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

pairs=[(0,1,2),(0,2,1),(1,2,0)]
def make_policy(alpha, act11, beta=0.0):
    mu={(0,1):1/3,(0,2):1/3,(1,2):1/3}; pol={}
    for i,j,k in pairs:
        q=[{0:alpha,k+1:1-alpha},{j+1:1.0},{i+1:1.0},{act11:1.0}]
        pol[(i,j)]=q
    return mu,pol

def value(r,mu,pol):
    tot=0
    for d,qs in pol.items():
        P=outP(r,d); rg=regret(r); ev=0
        for oi,q in enumerate(qs): ev+=P[oi]*sum(pa*rg[a] for a,pa in q.items())
        tot+=mu[d]*ev
    return tot

for act11 in [0,1,3]:
    mu,pol=make_policy(0.5,act11)
    best=(-1,None)
    for i in range(61):
        for j in range(61):
            for k in range(61):
                r=(i/60,j/60,k/60)
                if feasible(r):
                    v=value(r,mu,pol)
                    if v>best[0]: best=(v,r)
    print(f"act11={act11} grid worst={best[0]:.5f} r={np.round(best[1],3)}")
    r=best[1]; print("  accs",np.round(accs(r),3),"reg",np.round(regret(r),3))
    for d,qs in pol.items():
        P=outP(r,d)
        print("  ",d,"P=",np.round(P,3), [round(P[oi]*sum(pa*regret(r)[a] for a,pa in q.items()),4) for oi,q in enumerate(qs)])
