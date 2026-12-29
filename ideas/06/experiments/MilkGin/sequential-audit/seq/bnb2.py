# -*- coding: utf-8 -*-
"""float B&B v2：单项式多项式包裹，测盒子数与上界（探测）。"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import add, scale, mul, enclose, eval_poly

C = 0.2
P = 0.6
ONE = {(0,0,0):1}
X = {(1,0,0):1}; Y={(0,1,0):1}; Z={(0,0,1):1}
AM = add(ONE, scale(-C, add(X,Y,Z)))
A1 = add(scale(1-C,ONE), scale(C, add(X, scale(-1,add(Y,Z)))))
A2 = add(scale(1-C,ONE), scale(C, add(Y, scale(-1,add(X,Z)))))
A3 = add(scale(1-C,ONE), scale(C, add(Z, scale(-1,add(X,Y)))))

def barA1(x,y,z, Aa,Ab,Ac):
    omx=add(ONE,scale(-1,x))
    t1=mul(mul(x,x),Aa)
    t2=scale(0.5,mul(mul(x,omx),add(Ab,Ac)))
    omy=add(ONE,scale(-1,y)); omz=add(ONE,scale(-1,z))
    br=add(mul(y,Ab), mul(omy,add(scale(P,AM),scale(1-P,Ac))),
           mul(z,Ac), mul(omz,add(scale(P,AM),scale(1-P,Ab))))
    t3=scale(0.5,mul(omx,br))
    return add(t1,t2,t3)

B1=barA1(X,Y,Z,A1,A2,A3)
B2=barA1(Y,Z,X,A2,A3,A1)
B3=barA1(Z,X,Y,A3,A1,A2)
barA=scale(1/3,add(B1,B2,B3))
ACCS=[AM,A1,A2,A3]

def box_bound(L,U):
    Bmax=max(enclose(p,L,U)[1] for p in ACCS)
    bA=enclose(barA,L,U)
    return Bmax-bA[0]

def feasible(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        hi=1-C+C*(U[i]-L[j]-L[l])
        if hi<0.6-1e-12: return False
    return True

def bnb(target, cap=3_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; bad=[]
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U); n+=1; worst=max(worst,b)
        if b<=target: continue
        if max(U[k]-L[k] for k in range(3))<1e-3:
            bad.append((L,U,b)); continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    return worst,n,bad

for t in [0.09,0.085,0.0835,0.083]:
    w,n,bad=bnb(t)
    print(f"target={t:.5f} boxes={n} worst={w:.6f} unresolved={len(bad)}")
