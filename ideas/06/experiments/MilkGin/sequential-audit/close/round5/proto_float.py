# -*- coding: utf-8 -*-
"""float 原型：估 B&B 盒子数与紧点（非交付）。"""
import heapq, itertools
from math import comb

def f(x): return x*x*(1-2*x)
def Phi(r):
    M=max(r); return max(0.,2*M-1)+sum(f(x) for x in r)/3
def psi(h): return 2*h-1+h*h*(1-2*h)/3+2/81

# 候选多项式系数 dict float
def cands():
    P0={}
    for ax in range(3):
        k2=tuple(2 if a==ax else 0 for a in range(3))
        k3=tuple(3 if a==ax else 0 for a in range(3))
        P0[k2]=P0.get(k2,0)+1/3; P0[k3]=P0.get(k3,0)-2/3
    out=[P0]
    for ax in range(3):
        lin={(0,0,0):-1}
        k1=tuple(1 if a==ax else 0 for a in range(3))
        lin[k1]=2
        c=dict(P0)
        for k,v in lin.items(): c[k]=c.get(k,0)+v
        out.append(c)
    return out

def tensor(p):
    T=[[[0.]*4 for _ in range(4)] for _ in range(4)]
    for (i,j,k),v in p.items(): T[i][j][k]=v
    return T

def bern(T,a,b):
    w=[b[i]-a[i] for i in range(3)]
    D=[[[0.]*4 for _ in range(4)] for _ in range(4)]
    for i in range(4):
        for j in range(4):
            for k in range(4):
                v=T[i][j][k]
                if v==0: continue
                for p in range(i+1):
                    cp=comb(i,p)*a[0]**(i-p)*w[0]**p
                    for q in range(j+1):
                        cq=comb(j,q)*a[1]**(j-q)*w[1]**q
                        for rr in range(k+1):
                            cr=comb(k,rr)*a[2]**(k-rr)*w[2]**rr
                            D[p][q][rr]+=v*cp*cq*cr
    B=D
    for ax in range(3):
        Bn=[[[0.]*4 for _ in range(4)] for _ in range(4)]
        for x in range(4):
            for y in range(4):
                if ax==0:
                    seq=[B[i][x][y] for i in range(4)]
                    tb=[seq[0],seq[0]+seq[1]/3,seq[0]+2*seq[1]/3+seq[2]/3,seq[0]+seq[1]+seq[2]+seq[3]]
                    for i in range(4): Bn[i][x][y]=tb[i]
                elif ax==1:
                    seq=[B[x][j][y] for j in range(4)]
                    tb=[seq[0],seq[0]+seq[1]/3,seq[0]+2*seq[1]/3+seq[2]/3,seq[0]+seq[1]+seq[2]+seq[3]]
                    for j in range(4): Bn[x][j][y]=tb[j]
                else:
                    seq=[B[x][y][k] for k in range(4)]
                    tb=[seq[0],seq[0]+seq[1]/3,seq[0]+2*seq[1]/3+seq[2]/3,seq[0]+seq[1]+seq[2]+seq[3]]
                    for k in range(4): Bn[x][y][k]=tb[k]
        B=Bn
    return max(B[i][j][k] for i in range(4) for j in range(4) for k in range(4))

def feas(a,b,h):
    for i in range(3):
        o=[x for x in range(3) if x!=i]
        if a[o[0]]+a[o[1]]-b[i]>h: return False
    return True

def certify(h, target, maxb=200000):
    Ts=[tensor(c) for c in cands()]
    root=((0,0,0),(1,1,1))
    ub0=max(bern(T,*root) for T in Ts)
    pq=[(-ub0,0,0,root[0],root[1])]; cnt=1; worst=ub0; dm=0
    while pq:
        neg,d,_,a,b=heapq.heappop(pq); ub=-neg; dm=max(dm,d)
        if ub<=target:
            worst=min(worst,ub); return True,cnt,dm,worst
        if not feas(a,b,h): continue
        w=[b[i]-a[i] for i in range(3)]
        ax=max(range(3),key=lambda i:w[i]); mid=(a[ax]+b[ax])/2
        for lo,hi in ((a[ax],mid),(mid,b[ax])):
            aa,bb=list(a),list(b); aa[ax],bb[ax]=lo,hi; aa,bb=tuple(aa),tuple(bb)
            if not feas(aa,bb,h): continue
            u=max(bern(T,aa,bb) for T in Ts); cnt+=1
            heapq.heappush(pq,(-u,d+1,cnt,aa,bb))
            if cnt>maxb: return False,cnt,dm,ub
    return True,cnt,dm,None

for h in [0.6,0.603,0.61,0.625,1.0]:
    t=psi(h)
    ok,n,dm,ub=certify(h,t)
    print(f"h={h} psi={t:.6f} plat={2*h-1:.6f} ok={ok} boxes={n} depth={dm} ub={ub}")
