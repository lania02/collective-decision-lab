"""Float prototype of interval B&B upper bound; calibrate leaves / bound."""
import numpy as np, heapq

C=0.2
# policy
ALPHA=0.53; BETA=0.5
designs=[(0,1,2),(0,2,1),(1,2,0)]

def acc_interval(box):
    # box: list of (lo,hi) for r1,r2,r3; return per action (lo,hi)
    (l1,u1),(l2,u2),(l3,u3)=box
    def lin(c1,c2,c3,d, lo_hi):
        # d + c1 r1+c2 r2+c3 r3
        vals=[d+c1*l1+c2*l2+c3*l3, d+c1*u1+c2*u2+c3*u3,
              d+c1*l1+c2*l2+c3*u3, d+c1*u1+c2*u2+c3*l3,
              d+c1*l1+c2*u2+c3*l3, d+c1*u1+c2*l2+c3*u3,
              d+c1*u1+c2*u2+c3*l3, d+c1*l1+c2*u2+c3*u3]
        return (min(vals),max(vals))
    maj=lin(-C,-C,-C,1,None)
    j1=lin(C,-C,-C,1-C,None)
    j2=lin(-C,C,-C,1-C,None)
    j3=lin(-C,-C,C,1-C,None)
    return [maj,j1,j2,j3]

def feasible_box(box):
    # box intersects D iff for every i, max(r_i-r_j-r_l) >= -1
    def expr(i,j,k):
        li,ui=box[i]; lj,uj=box[j]; lk,uk=box[k]
        return ui-lj-lk  # max of expression
    return expr(0,1,2)>=-1-1e-12 and expr(1,0,2)>=-1-1e-12 and expr(2,0,1)>=-1-1e-12

def outP_interval(box,i,j):
    (li,ui),(lj,uj)=box[i],box[j]
    def prod(a,b):
        lo=min(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]); hi=max(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
        return (lo,hi)
    ri=(li,ui); rj=(lj,uj); onei=(1-ui,1-li); onej=(1-uj,1-lj)
    return [prod(onei,onej),prod(onei,rj),prod(ri,onej),prod(ri,rj)]

def E_ub(box):
    acc=acc_interval(box)
    hi=[a[1] for a in acc]; lo=[a[0] for a in acc]
    besthi=max(hi)
    R=[(besthi-lo[a]) for a in range(4)]
    E=0.0
    for i,j,k in designs:
        Pd=outP_interval(box,i,j)
        ev=(Pd[0][1]*(ALPHA*R[0]+(1-ALPHA)*R[k+1])
            +Pd[1][1]*R[j+1]+Pd[2][1]*R[i+1]
            +Pd[3][1]*(BETA*R[i+1]+(1-BETA)*R[j+1]))
        E+=ev/3
    return E

def bb(U_target, min_width=0.004, max_leaves=200000):
    root=[(0,1),(0,1),(0,1)]
    heap=[(-E_ub(root),0,root)]
    leaves=0; worst=0.0; covered=0; residual=0.0
    while heap and leaves<max_leaves:
        _,_,box=heapq.heappop(heap)
        if not feasible_box(box): continue
        ub=E_ub(box)
        worst=max(worst,ub)
        if ub<=U_target:
            covered+=1; continue
        w=max(box[a][1]-box[a][0] for a in range(3))
        if w<=min_width:
            residual=max(residual,ub); leaves+=1; continue
        # split longest
        ax=max(range(3),key=lambda a:box[a][1]-box[a][0])
        lo,hi=box[ax]; mid=(lo+hi)/2
        b1=[b[:] for b in box]; b2=[b[:] for b in box]
        b1[ax]=(lo,mid); b2[ax]=(mid,hi)
        heapq.heappush(heap,(-E_ub(b1),0,b1))
        heapq.heappush(heap,(-E_ub(b2),0,b2))
        leaves+=1
    return worst,covered,residual,leaves

for U in [0.098,0.097,0.0965,0.096]:
    worst,covered,residual,leaves=bb(U)
    print(f"U_target={U}: worst={worst:.5f} residual={residual:.5f} leaves={leaves} covered={covered}")
