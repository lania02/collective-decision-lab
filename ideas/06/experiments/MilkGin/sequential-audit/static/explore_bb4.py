# -*- coding: utf-8 -*-
"""Float B&B prototype: region-unanimous vertex-exact linear regret bound."""
import itertools, numpy as np
C=0.2; Q=0.52203284
pairs=[(0,1,2),(0,2,1),(1,2,0)]

def acc_at(r):
    x,y,z=r
    return [1-C*(x+y+z),1-C+C*(x-y-z),1-C+C*(y-x-z),1-C+C*(z-x-y)]

def vertices(box):
    ls=[b[0] for b in box]; us=[b[1] for b in box]
    return [tuple(ls[a] if b==0 else us[a] for a in range(3)) for b in itertools.product((0,1),repeat=3)]

def regret_vertex(box):
    """Unanimous best at vertices -> exact linear-regret vertex upper bounds. None if mixed."""
    vs=vertices(box)
    bests={int(np.argmax(acc_at(v))) for v in vs}
    if len(bests)!=1: return None
    bs=bests.pop(); R=[-1e18]*4
    for v in vs:
        a=acc_at(v)
        for q in range(4): R[q]=max(R[q],a[bs]-a[q])
    return [max(0,r) for r in R]

def regret_decoupled(L,U):
    reg=[0.0]*4
    for i in range(3):
        jl=[k for k in range(3) if k!=i]
        reg[i+1]=max(0.0,max(2*C*(U[j]-L[i]) for j in jl),C*(1-2*L[i]))
    reg[0]=max(0.0,max(C*(2*U[i]-1) for i in range(3)))
    return reg

def p_ub(L,U,i,j,o):
    li,ui,lj,uj=L[i],U[i],L[j],U[j]
    return [(1-li)*(1-lj),(1-li)*uj,ui*(1-lj),ui*uj][o]

def feasible(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        if 1-C+C*(U[i]-L[j]-L[l])<3/5-1e-12: return False
    return True

def Eub(L,U,use_vertex=True):
    R=regret_vertex(list(zip(L,U))) if use_vertex else None
    if R is None:
        if not use_vertex: return 1e9
        R=regret_decoupled(L,U)
    E=0.0
    for i,j,k in pairs:
        ev=p_ub(L,U,i,j,0)*(Q*R[0]+(1-Q)*R[k+1])+p_ub(L,U,i,j,1)*R[j+1]+p_ub(L,U,i,j,2)*R[i+1]+p_ub(L,U,i,j,3)*0.5*(R[i+1]+R[j+1])
        E+=ev/3
    return E

def bnb(target,mw=0.004,cap=300000):
    root=([0,0,0],[1,1,1]); stack=[root]; n=0; worst=0; bad=0; covered=0
    while stack and n<cap:
        L,U=stack.pop(); n+=1
        if not feasible(L,U): continue
        b=Eub(L,U)
        if b<=target: covered+=1; worst=max(worst,b); continue
        w=max(U[k]-L[k] for k in range(3))
        if w<=mw:
            bad+=1; worst=max(worst,b); continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1,U1=list(L),list(U); L2,U2=list(L),list(U); U1[ax]=mid; L2[ax]=mid
        stack.append((L1,U1)); stack.append((L2,U2))
    return worst,n,bad,covered

for tgt in [0.0957434,0.096,0.097]:
    worst,n,bad,covered=bnb(tgt)
    print(f"target={tgt:.5f} boxes={n} bad={bad} covered={covered} worst={worst:.6f}")
