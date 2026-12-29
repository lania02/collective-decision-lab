# -*- coding: utf-8 -*-
"""Benchmark: Fraction 盒子包裹速度。"""
import time, random
from fractions import Fraction as F

C = F(1,5)
P = F(3,5)

def regret_upper(L, U):
    reg = [F(0)]*4
    for i in range(3):
        jl = [k for k in range(3) if k != i]
        u_ji = max(2*C*(U[j]-L[i]) for j in jl)
        u_iM = C*(1-2*L[i])
        reg[i+1] = max(F(0), u_ji, u_iM)
    reg[0] = max(F(0), max(C*(2*U[i]-1) for i in range(3)))
    return reg

def box_bound(L, U):
    reg = regret_upper(L, U)
    E = F(0)
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        E += F(1,3)*U[i]*U[i]*reg[i+1]
        E += F(1,3)*U[i]*(1-L[i])*(F(1,2)*reg[j+1]+F(1,2)*reg[l+1])
        for jj in others:
            ll = [k for k in others if k != jj][0]
            E += F(1,3)*F(1,2)*(1-L[i])*U[jj]*reg[jj+1]
            E += F(1,3)*F(1,2)*(1-L[i])*(1-L[jj])*(P*reg[0]+(1-P)*reg[ll+1])
    return E

rng = random.Random(0)
boxes = []
for _ in range(20000):
    L = tuple(F(rng.random()//0.1/10) for _ in range(3))
    U = tuple(F(rng.random()//0.1/10)+F(1,10) for _ in range(3))
    boxes.append((L,U))

t0=time.time()
vals=[]
for L,U in boxes:
    vals.append(box_bound(L,U))
dt=time.time()-t0
print(f"20000 Fraction boxes: {dt:.2f}s, per box {dt/20000*1000:.3f}ms")
print("sample bound:", float(vals[0]))
