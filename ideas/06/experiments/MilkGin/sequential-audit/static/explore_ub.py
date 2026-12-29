"""Float: max terminal B&B bound vs alpha, to pick tightest rational U."""
C=0.2; designs=[(0,1,2),(0,2,1),(1,2,0)]
def regret_ub(L,U):
    reg=[0.0]*4
    for i in range(3):
        jl=[k for k in range(3) if k!=i]
        reg[i+1]=max(0.0,max(2*C*(U[j]-L[i]) for j in jl),C*(1-2*L[i]))
    reg[0]=max(0.0,max(C*(2*U[i]-1) for i in range(3)))
    return reg
def p_ub(L,U,i,j,o):
    li,ui,lj,uj=L[i],U[i],L[j],U[j]
    return [(1-li)*(1-lj),(1-li)*uj,ui*(1-lj),ui*uj][o]
def feasible(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        if 1-C+C*(U[i]-L[j]-L[l])<3/5-1e-12: return False
    return True
def Eub(L,U,alpha,beta):
    reg=regret_ub(L,U); E=0.0
    for i,j,k in designs:
        ev=p_ub(L,U,i,j,0)*(alpha*reg[0]+(1-alpha)*reg[k+1])+p_ub(L,U,i,j,1)*reg[j+1]+p_ub(L,U,i,j,2)*reg[i+1]+p_ub(L,U,i,j,3)*(beta*reg[i+1]+(1-beta)*reg[j+1])
        E+=ev/3
    return E

def terminal_max(alpha,beta,mw=0.005):
    stack=[([0,0,0],[1,1,1])]; worst=0.0; n=0
    while stack:
        L,U=stack.pop(); n+=1
        if not feasible(L,U): continue
        b=Eub(L,U,alpha,beta)
        w=max(U[k]-L[k] for k in range(3))
        if w<=mw:
            worst=max(worst,b); continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1,U1=list(L),list(U); L2,U2=list(L),list(U); U1[ax]=mid; L2[ax]=mid
        stack.append((L1,U1)); stack.append((L2,U2))
    return worst,n

for alpha in [0.5,0.52,0.53,0.54,0.55]:
    worst,n=terminal_max(alpha,0.5)
    print(f"alpha={alpha:.2f} terminal_max={worst:.5f} boxes={n}")
