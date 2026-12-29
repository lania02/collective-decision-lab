"""Extract LP primal policy (reuse probe solver) and evaluate; locate worst world."""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from probe_lp2 import make_worlds, action_regret
from probe_optimal_static import solve_static_optimal_design

designs = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
R = make_worlds(0.025, 0.6)
v0, mu, res = solve_static_optimal_design(R, 0.2, 'global4')
print("v =", v0)

# rebuild blocks and idx exactly like probe
c=0.2; reg = action_regret(R, c, 'global4'); W,A=reg.shape
blocks=[]
for (k,l) in designs:
    if k==l:
        outs=[0,1,2]
        P=np.stack([(1-R[:,k])**2,2*R[:,k]*(1-R[:,k]),R[:,k]**2],axis=1)
    else:
        outs=[(0,0),(0,1),(1,0),(1,1)]
        P=np.stack([(1-R[:,k])*(1-R[:,l]),(1-R[:,k])*R[:,l],R[:,k]*(1-R[:,l]),R[:,k]*R[:,l]],axis=1)
    blocks.append((k,l,outs,P))
idx={}; n=0
for di,(k,l,outs,P) in enumerate(blocks):
    for oi in range(len(outs)):
        for a in range(A):
            idx[(di,oi,a)]=n; n+=1

policy={}
for di,(k,l,outs,P) in enumerate(blocks):
    qs=[]
    for oi,o in enumerate(outs):
        q=np.array([res.x[idx[(di,oi,a)]] for a in range(A)]); s=q.sum()
        qs.append(q/s if s>1e-9 else q)
    policy[(k,l)]=qs
print("mu=",np.round(mu,5))

C=0.2
def accs(r):
    r1,r2,r3=r
    return np.array([1-C*(r1+r2+r3),1-C+C*(r1-r2-r3),1-C+C*(r2-r1-r3),1-C+C*(r3-r1-r2)])
def regret(r):
    a=accs(r); return a.max()-a
def feasible(r,tol=1e-12):
    r1,r2,r3=r
    if any(x<-tol or x>1+tol for x in r): return False
    a1=1-C+C*(r1-r2-r3);a2=1-C+C*(r2-r1-r3);a3=1-C+C*(r3-r1-r2)
    return min(a1,a2,a3)>=3/5-tol
def outP(r,d):
    k,l=d
    if k==l: return [(1-r[k])**2,2*r[k]*(1-r[k]),r[k]**2]
    return [(1-r[k])*(1-r[l]),(1-r[k])*r[l],r[k]*(1-r[l]),r[k]*r[l]]

def value(r):
    tot=0
    for di,d in enumerate(designs):
        if mu[di]<1e-9: continue
        qs=policy[d]; P=outP(r,d); rg=regret(r); ev=0
        for oi,q in enumerate(qs): ev+=P[oi]*float(np.dot(q,rg))
        tot+=mu[di]*ev
    return tot

best=(-1,None)
for i in range(41):
    for j in range(41):
        for k in range(41):
            r=(i/40,j/40,k/40)
            if feasible(r):
                v=value(r)
                if v>best[0]: best=(v,r)
print("grid worst:",best)

rng=np.random.default_rng(7); worst=(-1,None)
for _ in range(300000):
    r=rng.random(3)
    if feasible(r):
        v=value(r)
        if v>worst[0]: worst=(v,r)
print("random worst:",worst)

r=best[1]
print("\nworst world r=",r,"accs=",np.round(accs(r),4),"regret=",np.round(regret(r),4))
for di,d in enumerate(designs):
    if mu[di]<1e-9: continue
    P=outP(r,d)
    print(" design",d,"P=",np.round(P,3))
    for oi,q in enumerate(policy[d]):
        print("   out",blocks[di][2][oi], "q=",np.round(q,3),"ev=",round(P[oi]*float(np.dot(q,regret(r))),4))
