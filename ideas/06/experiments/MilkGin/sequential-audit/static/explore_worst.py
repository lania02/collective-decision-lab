# -*- coding: utf-8 -*-
"""定位解耦界 B&B 的最坏终端盒子（float 探测，非证书）。"""
import itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_static as C
from fractions import Fraction as F

C2=0.2; Q=0.52203284
pairs=[(0,1,2),(0,2,1),(1,2,0)]

def acc_at(r):
    x,y,z=r
    return [1-C2*(x+y+z),1-C2+C2*(x-y-z),1-C2+C2*(y-x-z),1-C2+C2*(z-x-y)]

def true_E(r):
    A=acc_at(r); REG=[max(A)-v for v in A]; E=0.0
    for i,j,k in pairs:
        ri,rj,rk=r[i],r[j],r[k]
        P00=(1-ri)*(1-rj);P01=(1-ri)*rj;P10=ri*(1-rj);P11=ri*rj
        E+=(P00*(Q*REG[0]+(1-Q)*REG[k+1])+P01*REG[j+1]+P10*REG[i+1]+P11*0.5*(REG[i+1]+REG[j+1]))/3
    return E

def regret_ub(L,U):
    reg=[0.0]*4
    for i in range(3):
        jl=[k for k in range(3) if k!=i]
        reg[i+1]=max(0.0,max(2*C2*(U[j]-L[i]) for j in jl),C2*(1-2*L[i]))
    reg[0]=max(0.0,max(C2*(2*U[i]-1) for i in range(3)))
    return reg

def box_Eub(L,U):
    reg=regret_ub(L,U); E=0.0
    for i,j,k in pairs:
        p00=(1-L[i])*(1-L[j]);p01=(1-L[i])*U[j];p10=U[i]*(1-L[j]);p11=U[i]*U[j]
        E+=(p00*(Q*reg[0]+(1-Q)*reg[k+1])+p01*reg[j+1]+p10*reg[i+1]+p11*0.5*(reg[i+1]+reg[j+1]))/3
    return E

def feasible(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        if 1-C2+C2*(U[i]-L[j]-L[l])<3/5-1e-12: return False
    return True

stack=[([0,0,0],[1,1,1])]; worst=[]; n=0
while stack:
    L,U=stack.pop(); n+=1
    if not feasible(L,U): continue
    b=box_Eub(L,U)
    w=max(U[k]-L[k] for k in range(3))
    if b<=0.0957434 or w<=1/1024:
        worst.append((b,L,U,true_E([(l+u)/2 for l,u in zip(L,U)])))
        continue
    ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
    L1,U1=list(L),list(U);L2,U2=list(L),list(U);U1[ax]=mid;L2[ax]=mid
    stack += [(L1,U1),(L2,U2)]
worst.sort(reverse=True)
print("boxes",n,"terminal",len(worst))
for b,L,U,te in worst[:8]:
    print(f"bound={b:.6f} true_center={te:.6f} L={[round(x,3) for x in L]} U={[round(x,3) for x in U]}")
