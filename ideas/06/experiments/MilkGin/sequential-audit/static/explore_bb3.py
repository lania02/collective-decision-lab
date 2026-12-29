"""Tight analytic regret bound B&B prototype (float), static policy."""
import heapq
C=0.2; ALPHA=0.53; BETA=0.5
designs=[(0,1,2),(0,2,1),(1,2,0)]

def regret_ub(L,U):
    reg=[0.0]*4
    for i in range(3):
        jl=[k for k in range(3) if k!=i]
        u_ji=max(2*C*(U[j]-L[i]) for j in jl)
        u_iM=C*(1-2*L[i])
        reg[i+1]=max(0.0,u_ji,u_iM)
    reg[0]=max(0.0,max(C*(2*U[i]-1) for i in range(3)))
    return reg

def outP_ub(L,U,i,j):
    def prod(a,b):
        vals=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
        return max(vals)
    ri=(L[i],U[i]); rj=(L[j],U[j]); oi=(1-U[i],1-L[i]); oj=(1-U[j],1-L[j])
    return [prod(oi,oj),prod(oi,rj),prod(ri,oj),prod(ri,rj)]

def feasible_box(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        hi=1-C+C*(U[i]-L[j]-L[l])
        if hi<3/5-1e-12: return False
    return True

def E_ub(L,U):
    reg=regret_ub(L,U); E=0.0
    for i,j,k in designs:
        P=outP_ub(L,U,i,j)
        ev=(P[0]*(ALPHA*reg[0]+(1-ALPHA)*reg[k+1])
            +P[1]*reg[j+1]+P[2]*reg[i+1]
            +P[3]*(BETA*reg[i+1]+(1-BETA)*reg[j+1]))
        E+=ev/3
    return E

def bb(U_target, min_width=0.005, cap=2_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; residual=0.0; bad=0; covered=0
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible_box(L,U): continue
        b=E_ub(L,U); n+=1; worst=max(worst,b)
        if b<=U_target: covered+=1; continue
        w=max(U[k]-L[k] for k in range(3))
        if w<=min_width:
            residual=max(residual,b); bad+=1; continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U)
        U1[ax]=mid;L2[ax]=mid
        stack.append((tuple(L1),tuple(U1))); stack.append((tuple(L2),tuple(U2)))
    return worst,covered,residual,bad,n

for tgt,mw in [(0.098,0.005),(0.098,0.003),(0.0975,0.003),(0.0975,0.002)]:
    worst,covered,residual,bad,n=bb(tgt,min_width=mw)
    print(f"target={tgt:.4f} mw={mw} boxes={n} covered={covered} unresolved={bad} residual={residual:.5f}")

