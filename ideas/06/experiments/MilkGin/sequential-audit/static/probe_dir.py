# -*- coding: utf-8 -*-
"""核对 Bernstein 上界方向：f_am(r) 与真实 E(r) 的大小关系（float 探测）。"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import exact_static as es
from fractions import Fraction as F

C=0.2; q=0.52203284; u=0.5
polys=[es.E_poly(am, F(1,2), F(52203284,100000000)) for am in range(4)]

def accs(r):
    x,y,z=r
    return [1-C*(x+y+z),1-C+C*(x-y-z),1-C+C*(y-x-z),1-C+C*(z-x-y)]

def true_E(r):
    A=accs(r); best=max(A); REG=[best-v for v in A]
    E=0.0; pairs=[(0,1,2),(0,2,1),(1,2,0)]
    for i,j,k in pairs:
        ri,rj=r[i],r[j]
        p00=(1-ri)*(1-rj); p01=(1-ri)*rj; p10=ri*(1-rj); p11=ri*rj
        E+=p00*(q*REG[0]+(1-q)*REG[1+k])+p01*REG[1+j]+p10*REG[1+i]+p11*(u*REG[1+i]+(1-u)*REG[1+j])
    return E/3

def feas(r):
    if any(x<0 or x>1 for x in r): return False
    A=accs(r); return min(A[1:])>=0.6-1e-12

rng=np.random.default_rng(0); n=0; f_ge=0; worst=-1e9
for _ in range(200000):
    r=rng.random(3)
    if not feas(r): continue
    n+=1; Et=true_E(r)
    fs=[float(es.peval(p,[F(x) for x in r])) for p in polys]
    fmax=max(fs)
    if fmax>=Et-1e-9: f_ge+=1
    worst=max(worst, Et-fmax)
    if n<=6: print(f"r={np.round(r,3)} E={Et:.6f} fmax={fmax:.6f} f={np.round(fs,5)}")
print("feasible",n,"fmax>=E_true:",f_ge,"max(E_true-fmax)=",worst)
