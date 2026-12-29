# -*- coding: utf-8 -*-
"""Float B&B prototype for improved symmetric policy; measure boxes / certified upper (probe)."""
import sys, time
C = 0.2

def make_bound(m, n):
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
            E += (1/3)*U[i]*U[i]*reg[i+1]
            E += (1/3)*U[i]*(1-L[i])*(m*reg[0] + (1-m)/2*reg[j+1] + (1-m)/2*reg[l+1])
            for jj in others:
                ll = [k for k in others if k != jj][0]
                E += (1/3)*0.5*(1-L[i])*U[jj]*reg[jj+1]
                E += (1/3)*0.5*(1-L[i])*(1-L[jj])*(n*reg[0] + (1-n)*reg[ll+1])
        return E
    return box_bound

def feasible(L, U):
    for i in range(3):
        j, l = [k for k in range(3) if k != i]
        if 1-C+C*(U[i]-L[j]-L[l]) < 0.6-1e-12:
            return False
    return True

def bnb(box_bound, target, min_side=1/2048, cap=2_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; unresolved=0
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U); n+=1; worst=max(worst,b)
        if b<=target: continue
        if max(U[k]-L[k] for k in range(3))<min_side:
            unresolved+=1; continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    return worst,n,unresolved

if __name__=='__main__':
    for m,n in [(0.037,0.598),(0.0385,0.598),(1/26,3/5),(0.037,0.6)]:
        bb=make_bound(m,n)
        for tgt in [0.082625]:
            t0=time.time(); w,k,un=bnb(bb,tgt); dt=time.time()-t0
            print(f"m={m:.4f} n={n:.4f} target={tgt:.5f} boxes={k} worst={w:.8f} unresolved={un} t={dt:.1f}s", flush=True)
