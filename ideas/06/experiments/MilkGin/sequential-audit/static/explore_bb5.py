# -*- coding: utf-8 -*-
"""Measure terminal worst-bound vs min_width with vertex-exact regret (no target prune)."""
import itertools, numpy as np
C=0.2; Q=0.52203284
pairs=[(0,1,2),(0,2,1),(1,2,0)]

def acc_at(r):
    x,y,z=r
    return [1-C*(x+y+z),1-C+C*(x-y-z),1-C+C*(y-x-z),1-C+C*(z-x-y)]
def vertices(box):
    ls=[b[0] for b in box]; us=[b[1] for b in box]
    return [tuple(ls[a] if b==0 else us[a] for a in range(3)) for b in itertools.product((0,1),repeat=3)]
def regret_bound(box):
    vs=vertices(box); bests={int(np.argmax(acc_at(v))) for v in vs}
    if len(bests)==1:
        bs=bests.pop(); R=[-1e18]*4
        for v in vs:
            a=acc_at(v)
            for q in range(4): R[q]=max(R[q],a[bs]-a[q])
        return [max(0,r) for r in R], True
    R=[0.0]*4
    for i in range(3):
        jl=[k for k in range(3) if k!=i]
        R[i+1]=max(0.0,max(2*C*(box[j][1]-box[i][0]) for j in jl),C*(1-2*box[i][0]))
    R[0]=max(0.0,max(C*(2*box[i][1]-1) for i in range(3)))
    return R, False
def p_ub(box,i,j,o):
    li,ui,lj,uj=box[i][0],box[i][1],box[j][0],box[j][1]
    return [(1-li)*(1-lj),(1-li)*uj,ui*(1-lj),ui*uj][o]
def feasible(box):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        if 1-C+C*(box[i][1]-box[j][0]-box[l][0])<3/5-1e-12: return False
    return True
def Eub(box):
    R,un=regret_bound(box); E=0.0
    for i,j,k in pairs:
        ev=p_ub(box,i,j,0)*(Q*R[0]+(1-Q)*R[k+1])+p_ub(box,i,j,1)*R[j+1]+p_ub(box,i,j,2)*R[i+1]+p_ub(box,i,j,3)*0.5*(R[i+1]+R[j+1])
        E+=ev/3
    return E,un

def bnb(mw,cap=400000):
    root=[(0,1),(0,1),(0,1)]; stack=[root]; n=0; worst=0; bad=0; mixed=0
    while stack and n<cap:
        box=stack.pop(); n+=1
        if not feasible(box): continue
        b,un=Eub(box); worst=max(worst,b)
        if not un: mixed+=1
        w=max(b[1]-b[0] for b in box)
        if w<=mw:
            if b>0.0957434: bad+=1
            continue
        ax=max(range(3),key=lambda k:box[k][1]-box[k][0]); mid=(box[ax][0]+box[ax][1])/2
        b1=[b[:] for b in box]; b2=[b[:] for b in box]; b1[ax]=(box[ax][0],mid); b2[ax]=(mid,box[ax][1])
        stack.append(b1); stack.append(b2)
    return worst,n,bad,mixed

for mw in [0.008,0.005,0.003,0.002]:
    worst,n,bad,mixed=bnb(mw)
    print(f"mw={mw} boxes={n} mixed={mixed} bad(>0.0957434)={bad} worst={worst:.6f}")
