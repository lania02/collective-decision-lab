# -*- coding: utf-8 -*-
"""Float: confirm new dual optimum, optimal policy q, worst chamber."""
import numpy as np

C=0.2
Q=0.52203284
pairs=[(0,1,2),(0,2,1),(1,2,0)]

def accs(R):
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    return np.stack([1-C*(r1+r2+r3),1-C+C*(r1-r2-r3),1-C+C*(r2-r1-r3),1-C+C*(r3-r1-r2)],axis=1)
def feasible(R):
    ok=(R>=0).all(1)&(R<=1).all(1)
    r1,r2,r3=R[:,0],R[:,1],R[:,2]
    a1=1-C+C*(r1-r2-r3);a2=1-C+C*(r2-r1-r3);a3=1-C+C*(r3-r1-r2)
    return ok&(np.minimum(np.minimum(a1,a2),a3)>=3/5-1e-12)

def policy_E(R, q=Q):
    A=accs(R); REG=A.max(1,keepdims=True)-A
    N=len(R); E=np.zeros(N)
    for i,j,k in pairs:
        ri,rj,rk=R[:,i],R[:,j],R[:,k]
        P00=(1-ri)*(1-rj); P01=(1-ri)*rj; P10=ri*(1-rj); P11=ri*rj
        ev=(P00*(q*REG[:,0]+(1-q)*REG[:,k+1])
            +P01*REG[:,j+1]+P10*REG[:,i+1]
            +P11*0.5*(REG[:,i+1]+REG[:,j+1]))
        E+=ev/3
    return E

# grid
pts=[]
for i in range(81):
    for j in range(81):
        for k in range(81):
            pts.append((i/80,j/80,k/80))
G=np.array(pts); G=G[feasible(G)]
Eg=policy_E(G); ig=np.argmax(Eg)
print("grid worst",Eg[ig],G[ig])

rng=np.random.default_rng(1); X=rng.random((800000,3)); X=X[feasible(X)]
Er=policy_E(X); ir=np.argmax(Er)
print("rand worst",Er[ir],X[ir])

# scan q
for q in [0.50,0.52,0.52203284,0.525,0.53,0.55]:
    Eg=policy_E(G,q); Er=policy_E(X,q)
    print(f"q={q:.6f} gridmax={Eg.max():.6f} randmax={Er.max():.6f}")

# closed-form dual check
p=0.39348315468; q0=0.0170569087; t=0.116136084894
u=1-p
def f(u): return u*(4-u-2*u*u)
def g(q): return (1-q)**2*(1-2*q)
V=(g(q0)*f(u)+u*u*(1-2*q0)*(2*q0-q0*q0))/(5*(3*g(q0)+u*u))
print("closed-form V =",V)
