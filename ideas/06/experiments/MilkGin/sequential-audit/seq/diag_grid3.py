# -*- coding: utf-8 -*-
"""诊断 v3：\bar A 展开为单项式多项式，紧包裹后比较 box_bound 松紧。"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from poly import add, scale, mul, enclose, eval_poly
from eval_strategy import E_world

C = 0.2
P = 0.6
ONE = {(0,0,0):1}
X = {(1,0,0):1}; Y={(0,1,0):1}; Z={(0,0,1):1}

AM = add(ONE, scale(-C, add(X, add(Y,Z))))
A1 = add(scale(1-C,ONE), scale(C, add(X, scale(-1,add(Y,Z)))))
A2 = add(scale(1-C,ONE), scale(C, add(Y, scale(-1,add(X,Z)))))
A3 = add(scale(1-C,ONE), scale(C, add(Z, scale(-1,add(X,Y)))))

def barA1(Xv,Yv,Zv, Aa,Ab,Ac):
    x=Xv; y=Yv; z=Zv
    omx = add(ONE, scale(-1,x))
    t1 = mul(mul(x,x), Aa)
    x1mx = mul(x,omx)
    t2 = scale(0.5, mul(x1mx, add(Ab,Ac)))
    omy = add(ONE,scale(-1,y)); omz=add(ONE,scale(-1,z))
    br = add(mul(y,Ab),
             mul(omy, add(scale(P,AM),scale(1-P,Ac))),
             mul(z,Ac),
             mul(omz, add(scale(P,AM),scale(1-P,Ab))))
    t3 = scale(0.5, mul(omx,br))
    return add(t1,add(t2,t3))

B1 = barA1(X,Y,Z, A1,A2,A3)
B2 = barA1(Y,Z,X, A2,A3,A1)
B3 = barA1(Z,X,Y, A3,A1,A2)
barA = scale(1/3, add(B1,add(B2,B3)))
print("barA monomials:", len(barA))

def acc_hi(i, L, U):
    polys=[AM,A1,A2,A3]
    return max(enclose(p,L,U)[1] for p in polys)

def box_bound(L,U):
    bA = enclose(barA,L,U)
    return acc_hi(0,L,U) - bA[0]

step=0.1
centers=np.arange(step/2,1,step)
high=[]
for i in centers:
    for j in centers:
        for k in centers:
            L=(max(0,i-step/2),max(0,j-step/2),max(0,k-step/2))
            U=(min(1,i+step/2),min(1,j+step/2),min(1,k+step/2))
            b=box_bound(L,U); e=E_world((i,j,k),0.6,0.5)
            if b>0.083 or e>0.082:
                high.append((round(b,4),round(e,4),(round(i,2),round(j,2),round(k,2))))
for h in sorted(high,reverse=True)[:20]: print(h)
print("cells high:",len(high))
print("root bound:", box_bound((0,0,0),(1,1,1)))
# 校验多项式在若干点等于 E 的互补（acc）
for r in [(0.3,0.875,0.3),(0.07,0.07,0.07),(0.275,0.275,0.85),(0.85,0.25,0.25)]:
    a=eval_poly(barA,r)
    # 真实最优准确率
    acc=[1-C*sum(r),1-C+C*(r[0]-r[1]-r[2]),1-C+C*(r[1]-r[0]-r[2]),1-C+C*(r[2]-r[0]-r[1])]
    print(r, "barA=%.5f best=%.5f E=%.5f"%(a,max(acc),E_world(r,0.6,0.5)))
