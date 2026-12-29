"""Region-aware interval B&B prototype (float). Vertex-exact linear regret."""
import numpy as np, heapq, itertools

C=0.2; ALPHA=0.53; BETA=0.5
designs=[(0,1,2),(0,2,1),(1,2,0)]

def acc_at(r):
    x,y,z=r
    return np.array([1-C*(x+y+z),1-C+C*(x-y-z),1-C+C*(y-x-z),1-C+C*(z-x-y)])

def vertices(box):
    ls=[b[0] for b in box]; us=[b[1] for b in box]
    out=[]
    for bits in itertools.product((0,1),repeat=3):
        out.append(tuple(ls[a] if bits[a]==0 else us[a] for a in range(3)))
    return out

def best_at(r):
    return int(np.argmax(acc_at(r)))

def feasible_box(box):
    for i in range(3):
        j,k=[a for a in range(3) if a!=i]
        if box[i][1]-box[j][0]-box[k][0] < -1-1e-12: return False
    return True

def regret_ub(box):
    """If unanimous best action at vertices, return exact linear-regret upper bounds.
    Else return None."""
    vs=vertices(box)
    bests={best_at(v) for v in vs}
    if len(bests)!=1: return None
    bstar=bests.pop()
    # R_a = acc_bstar - acc_a linear; max over vertices
    R=[-1e9]*4
    for v in vs:
        a=acc_at(v)
        for q in range(4): R[q]=max(R[q],a[bstar]-a[q])
    return R

def outP_interval(box,i,j):
    (li,ui),(lj,uj)=box[i],box[j]
    def prod(a,b):
        vals=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]]
        return (min(vals),max(vals))
    ri=(li,ui); rj=(lj,uj); oi=(1-ui,1-li); oj=(1-uj,1-lj)
    return [prod(oi,oj),prod(oi,rj),prod(ri,oj),prod(ri,rj)]

def E_ub(box):
    R=regret_ub(box)
    if R is None: return 1e9  # mixed region, must split
    E=0.0
    for i,j,k in designs:
        Pd=outP_interval(box,i,j)
        ev=(Pd[0][1]*(ALPHA*R[0]+(1-ALPHA)*R[k+1])
            +Pd[1][1]*R[j+1]+Pd[2][1]*R[i+1]
            +Pd[3][1]*(BETA*R[i+1]+(1-BETA)*R[j+1]))
        E+=ev/3
    return E

def bb(U_target, min_width=0.005, max_leaves=400000):
    root=[(0,1),(0,1),(0,1)]
    heap=[(0,root)]; leaves=0; worst=0.0; residual=0.0; covered=0; mixed=0
    while heap and leaves<max_leaves:
        _,box=heapq.heappop(heap)
        if not feasible_box(box): continue
        ub=E_ub(box)
        if ub>1e8:
            mixed+=1
        worst=max(worst,ub)
        if ub<=U_target:
            covered+=1; continue
        w=max(box[a][1]-box[a][0] for a in range(3))
        if w<=min_width:
            residual=max(residual,ub); leaves+=1; continue
        ax=max(range(3),key=lambda a:box[a][1]-box[a][0])
        lo,hi=box[ax]; mid=(lo+hi)/2
        b1=[b[:] for b in box]; b2=[b[:] for b in box]
        b1[ax]=(lo,mid); b2[ax]=(mid,hi)
        heapq.heappush(heap,(0,b1)); heapq.heappush(heap,(0,b2))
        leaves+=1
    return worst,covered,residual,leaves,mixed

for U in [0.097,0.0965,0.096]:
    worst,covered,residual,leaves,mixed=bb(U)
    print(f"U={U}: worst={worst:.5f} residual={residual:.5f} leaves={leaves} covered={covered} mixed={mixed}")
