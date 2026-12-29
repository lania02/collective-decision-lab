# -*- coding: utf-8 -*-
import numpy as np
C = 0.2

def accs(r):
    r1, r2, r3 = r
    maj = 1 - C * (r1 + r2 + r3)
    a1 = 1 - C + C * (r1 - r2 - r3)
    a2 = 1 - C + C * (r2 - r1 - r3)
    a3 = 1 - C + C * (r3 - r1 - r2)
    return [maj, a1, a2, a3]

def R(r, a):
    A = accs(r)
    return (max(A) - A[a]) / C

def f(x): return x*x*(1-2*x)
def Phi(r):
    M=max(r); return max(0.,2*M-1)+sum(f(x) for x in r)/3

def psi_rep_regret(r, i):
    # 设计 (i,i)，00->MAJ,01->MAJ,11->J_i
    ri = r[i]
    p11 = ri*ri
    return (1-p11)*R(r,0) + p11*R(r,i+1)

for r in [(0.61,1/3,1/3),(0.5,0.5,0.2),(0.7,0.3,0.3),(0.333,0.333,0.333),(0.8,0.2,0.2)]:
    A=accs(r)
    print("r=",r,"acc=", [round(x,4) for x in A])
    print("  Phi=",round(Phi(r),6), " R_MAJ=",round(R(r,0),6), " R_J=", [round(R(r,k+1),6) for k in range(3)])
    print("  rep0=",round(psi_rep_regret(r,0),6)," rep1=",round(psi_rep_regret(r,1),6)," rep2=",round(psi_rep_regret(r,2),6))
