# -*- coding: utf-8 -*-
"""诊断 v2：E = B - \bar A，对 \bar A 多项式做区间包裹，比较粗网格上界松紧。"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eval_strategy import E_world

C = 0.2
P = 0.6

def acc_iv(L, U):
    """各动作 acc 的区间 (lo,hi)。"""
    l0,l1,l2=L; u0,u1,u2=U
    M = (1-C*(u0+u1+u2), 1-C*(l0+l1+l2))
    def one(i):
        j,l=[k for k in range(3) if k!=i]
        lo=1-C+C*(L[i]-U[j]-U[l]); hi=1-C+C*(U[i]-L[j]-L[l])
        return (lo,hi)
    return [M, one(0), one(1), one(2)]

def barA1(L,U,acc):
    """根类 1 的期望准确率区间 (lo,hi)，acc 为各动作区间。"""
    x=(L[0],U[0]); y=(L[1],U[1]); z=(L[2],U[2])
    def mul(a,b): return (a[0]*b[0], a[1]*b[1])
    def add(*ts): return (sum(t[0] for t in ts), sum(t[1] for t in ts))
    def scale(s,a): return (s*a[0], s*a[1])
    AM,A1,A2,A3 = acc
    # x^2 A1
    t1 = mul(mul(x,x), A1)
    # x(1-x)(A2+A3)/2
    x1mx = mul(x, (1-U[0], 1-L[0]))
    t2 = scale(0.5, mul(x1mx, add(A2,A3)))
    # (1-x)/2 [ y A2 + (1-y)(p AM+(1-p)A3) + z A3 + (1-z)(p AM+(1-p)A2) ]
    omx = (1-U[0], 1-L[0])
    br = add(mul(y,A2),
             mul((1-U[1],1-L[1]), add(scale(P,AM), scale(1-P,A3))),
             mul(z,A3),
             mul((1-U[2],1-L[2]), add(scale(P,AM), scale(1-P,A2))))
    t3 = scale(0.5, mul(omx, br))
    return add(t1,t2,t3)

def barA(L,U,acc):
    a1=barA1(L,U,acc)
    # 循环置换
    def perm(v): return (v[1],v[2],v[0])
    L2,U2=perm(L),perm(U)
    acc2=[acc[0],acc[2],acc[3],acc[1]]
    a2=barA1(L2,U2,acc2)
    L3,U3=perm(L2),perm(U2)
    acc3=[acc[0],acc[3],acc[1],acc[2]]
    a3=barA1(L3,U3,acc3)
    lo=(a1[0]+a2[0]+a3[0])/3; hi=(a1[1]+a2[1]+a3[1])/3
    return (lo,hi)

def box_bound2(L,U):
    acc=acc_iv(L,U)
    Bmax=max(a[1] for a in acc)
    bA=barA(L,U,acc)
    return Bmax - bA[0]

step=0.1
centers=np.arange(step/2,1,step)
high=[]
for i in centers:
    for j in centers:
        for k in centers:
            L=(max(0,i-step/2),max(0,j-step/2),max(0,k-step/2))
            U=(min(1,i+step/2),min(1,j+step/2),min(1,k+step/2))
            b=box_bound2(L,U); e=E_world((i,j,k),0.6,0.5)
            if b>0.083 or e>0.082:
                high.append((round(b,4),round(e,4),(round(i,2),round(j,2),round(k,2))))
for h in sorted(high,reverse=True)[:20]: print(h)
print("cells high:",len(high))
# 全盒上界
print("root bound2:", box_bound2((0,0,0),(1,1,1)))
