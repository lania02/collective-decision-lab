# -*- coding: utf-8 -*-
"""float 原型：紧区间 B&B（直接对仿向差包裹），估计上界与盒子数（非证书）。"""
import numpy as np

C = 0.2
P = 0.6  # S4 MAJ 权重

def regret_upper(L, U):
    """返回 [reg_MAJ, reg_J1, reg_J2, reg_J3] 的盒内上界。"""
    # reg_i <= max(0, 2c max_j(U_j-L_i), c(1-2L_i))
    reg = [0.0]*4
    for i in range(3):
        jl = [k for k in range(3) if k != i]
        u_ji = max(2*C*(U[j]-L[i]) for j in jl)
        u_iM = C*(1-2*L[i])
        reg[i+1] = max(0.0, u_ji, u_iM)
    reg[0] = max(0.0, max(C*(2*U[i]-1) for i in range(3)))
    return reg

def box_bound(L, U):
    reg = regret_upper(L, U)
    E = 0.0
    for i in range(3):
        others = [k for k in range(3) if k != i]
        j, l = others
        # x1=1, c2=i ; x2=1 S1 J_i
        E += (1/3)*U[i]*U[i]*reg[i+1]
        # x2=0 S2: 1/2 J_j + 1/2 J_l
        E += (1/3)*U[i]*(1-L[i])*(0.5*reg[j+1]+0.5*reg[l+1])
        # x1=0
        for jj in others:
            ll = [k for k in others if k != jj][0]
            E += (1/3)*0.5*(1-L[i])*U[jj]*reg[jj+1]
            E += (1/3)*0.5*(1-L[i])*(1-L[jj])*(P*reg[0]+(1-P)*reg[ll+1])
    return E

def feasible_box(L, U):
    for i in range(3):
        j,l = [k for k in range(3) if k!=i]
        hi = 1-C+C*(U[i]-L[j]-L[l])
        if hi < 0.6-1e-12:
            return False
    return True

def bnb(U_target, cap=2_000_000):
    stack = [((0,0,0),(1,1,1))]
    n_box = 0; worst = 0.0; bad = []
    while stack and n_box < cap:
        L,U = stack.pop()
        if not feasible_box(L,U): continue
        b = box_bound(L,U)
        n_box += 1
        worst = max(worst,b)
        if b <= U_target:
            continue
        depth = max(U[k]-L[k] for k in range(3))
        if depth < 1e-4:
            bad.append((L,U,b)); continue
        ax = max(range(3), key=lambda k: U[k]-L[k])
        mid = (L[ax]+U[ax])/2
        L1=list(L); U1=list(U); L2=list(L); U2=list(U)
        U1[ax]=mid; L2[ax]=mid
        stack.append((tuple(L1),tuple(U1)))
        stack.append((tuple(L2),tuple(U2)))
    return worst, n_box, bad

if __name__ == '__main__':
    for tgt in [0.085, 0.0835, 0.0830, 0.0828]:
        worst, n, bad = bnb(tgt)
        print(f"target={tgt:.5f} boxes={n} worst_bound={worst:.8f} unresolved={len(bad)}")
