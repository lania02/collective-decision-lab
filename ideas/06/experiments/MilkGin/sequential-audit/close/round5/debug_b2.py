# -*- coding: utf-8 -*-
"""调试 block2：根盒上界、网格真值、 chamber 剪枝效果。"""
import heapq
from math import comb

def f(x): return x*x*(1-2*x)
def Phi(r):
    M=max(r); return max(0.,2*M-1)+sum(f(x) for x in r)/3
def psi(h): return 2*h-1+h*h*(1-2*h)/3+2/81

def cands():
    P0={}
    for ax in range(3):
        k2=tuple(2 if a==ax else 0 for a in range(3))
        k3=tuple(3 if a==ax else 0 for a in range(3))
        P0[k2]=P0.get(k2,0)+1/3; P0[k3]=P0.get(k3,0)-2/3
    out=[P0]
    for ax in range(3):
        c=dict(P0); k1=tuple(1 if a==ax else 0 for a in range(3))
        c[(0,0,0)]=c.get((0,0,0),0)-1; c[k1]=c.get(k1,0)+2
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

for h in [0.61]:
    Ts=[tensor(c) for c in cands()]
    root=((0,0,0),(1,1,1))
    print("root bern ub:", [round(bern(T,*root),5) for T in Ts])
    # 网格真值
    N=60; best=-1; bp=None
    for i in range(N+1):
        for j in range(N+1):
            for k in range(N+1):
                r=(i/N,j/N,k/N)
                if not feas(r,r,h): continue
                v=Phi(r)
                if v>best: best,v,bp=v,r
    print(f"grid max Phi={best:.6f} at {bp}, psi={psi(h):.6f}, plat={2*h-1:.6f}")
