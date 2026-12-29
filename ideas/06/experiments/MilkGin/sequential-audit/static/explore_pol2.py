"""Search symmetric rational policy; worst-case on dense grid + random."""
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

def make_policy(alpha, bmode):
    mu={(0,1):1/3,(0,2):1/3,(1,2):1/3}; pol={}
    for i,j,k in pairs:
        q00={0:alpha,k+1:1-alpha}
        if bmode=='maj': b={0:1.0}
        elif bmode=='i': b={i+1:1.0}
        elif bmode=='j': b={j+1:1.0}
        elif bmode=='k': b={k+1:1.0}
        elif bmode=='ij': b={i+1:0.5,j+1:0.5}
        pol[(i,j)]=[q00,{j+1:1.0},{i+1:1.0},b]
    return mu,pol

def value(r,mu,pol):
    tot=0
    for d,qs in pol.items():
        P=outP(r,d); rg=regret(r); ev=0
        for oi,q in enumerate(qs): ev+=P[oi]*sum(pa*rg[a] for a,pa in q.items())
        tot+=mu[d]*ev
    return tot

grid=[]
for i in range(51):
    for j in range(51):
        for k in range(51):
            r=(i/50,j/50,k/50)
            if feasible(r): grid.append(r)
grid=np.array(grid)
rng=np.random.default_rng(3)
_x=rng.random((400000,3)); rand=np.array([r for r in _x if feasible(r)])[:200000]

for bmode in ['maj','i','j','k','ij']:
    for alpha in [0.45,0.5,0.52,0.55,0.6]:
        mu,pol=make_policy(alpha,bmode)
        vg=max(value(r,mu,pol) for r in grid)
        vr=max(value(r,mu,pol) for r in rand)
        print(f"b={bmode:3s} alpha={alpha:.2f} maxgrid={vg:.5f} maxrand={vr:.5f}")
