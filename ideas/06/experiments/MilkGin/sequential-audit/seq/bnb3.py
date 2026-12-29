# -*- coding: utf-8 -*-
"""float B&B v3：紧仿向悔损包裹，测盒子数与上界（探测，非证书）。"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

C = 0.2
P = 3/5  # S4 MAJ 权重

def regret_upper(L, U):
    reg = [0.0]*4
    for i in range(3):
        jl = [k for k in range(3) if k != i]
        u_ji = max(2*C*(U[j]-L[i]) for j in jl)
        u_iM = C*(1-2*L[i])
        reg[i+1] = max(0.0, u_ji, u_iM)
    reg[0] = max(0.0, max(C*(2*U[i]-1) for i in range(3)))
    return reg

def box_bound(L, U):
    reg = regret_upper(L, U)
    E = 0.0
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        # x1=1, c2=i
        E += (1/3)*U[i]*U[i]*reg[i+1]
        E += (1/3)*U[i]*(1-L[i])*(0.5*reg[j+1]+0.5*reg[l+1])
        # x1=0
        for jj in others:
            ll = [k for k in others if k != jj][0]
            E += (1/3)*0.5*(1-L[i])*U[jj]*reg[jj+1]
            E += (1/3)*0.5*(1-L[i])*(1-L[jj])*(P*reg[0]+(1-P)*reg[ll+1])
    return E

def feasible(L, U):
    for i in range(3):
        j,l = [k for k in range(3) if k != i]
        if 1-C+C*(U[i]-L[j]-L[l]) < 0.6-1e-12:
            return False
    return True

def bnb(target, cap=2_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; bad=[]
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U); n+=1; worst=max(worst,b)
        if b<=target: continue
        if max(U[k]-L[k] for k in range(3))<2e-3:
            bad.append((L,U,b)); continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    return worst,n,bad

if __name__=='__main__':
    for t in [0.088,0.086,0.085,0.0845]:
        t0=time.time()
        w,n,bad=bnb(t)
        print(f"target={t:.5f} boxes={n} worst={w:.6f} unresolved={len(bad)} t={time.time()-t0:.1f}s", flush=True)
