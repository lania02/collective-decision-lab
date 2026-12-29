# -*- coding: utf-8 -*-
"""Float B&B v6: E=max_b E_b, E_b=acc_b - A_policy multilinear; box max at vertices (tight)."""
import itertools, time
C = 0.2

def make_policy(m, n):
    def accs(r):
        r1,r2,r3=r
        return [1-C*(r1+r2+r3),
                1-C+C*(r1-r2-r3), 1-C+C*(r2-r1-r3), 1-C+C*(r3-r1-r2)]
    def A_policy(r):
        R=[r[0],r[1],r[2]]; acc=accs(r); out=0.0
        for i in range(3):
            others=[k for k in range(3) if k!=i]; j,l=others
            A_L2=m*acc[0]+(1-m)/2*acc[j+1]+(1-m)/2*acc[l+1]
            e1=R[i]*(R[i]*acc[i+1]+(1-R[i])*A_L2)
            A_L4_j=n*acc[0]+(1-n)*acc[l+1]
            A_L4_l=n*acc[0]+(1-n)*acc[j+1]
            e2=(1-R[i])/2*(R[j]*acc[j+1]+(1-R[j])*A_L4_j+R[l]*acc[l+1]+(1-R[l])*A_L4_l)
            out+=e1+e2
        return out/3
    def box_bound(L,U):
        vs=list(itertools.product(*[(L[k],U[k]) for k in range(3)]))
        best=-1e9
        for v in vs:
            av=A_policy(v); ac=accs(v)
            for b in range(4):
                best=max(best, ac[b]-av)
        return best
    return box_bound

def feasible(L,U):
    for i in range(3):
        j,l=[k for k in range(3) if k!=i]
        if 1-C+C*(U[i]-L[j]-L[l]) < 0.6-1e-12: return False
    return True

def bnb(box_bound, target, min_side=1/2048, cap=2_000_000):
    stack=[((0,0,0),(1,1,1))]; n=0; worst=0.0; unresolved=0
    while stack and n<cap:
        L,U=stack.pop()
        if not feasible(L,U): continue
        b=box_bound(L,U); n+=1; worst=max(worst,b)
        if b<=target: continue
        if max(U[k]-L[k] for k in range(3))<min_side:
            unresolved+=1; continue
        ax=max(range(3),key=lambda k:U[k]-L[k]); mid=(L[ax]+U[ax])/2
        L1=list(L);U1=list(U);L2=list(L);U2=list(U);U1[ax]=mid;L2[ax]=mid
        stack += [(tuple(L1),tuple(U1)),(tuple(L2),tuple(U2))]
    return worst,n,unresolved

if __name__=='__main__':
    for m,n in [(0.037,0.598),(1/26,0.598),(1/26,3/5)]:
        bb=make_policy(m,n)
        t0=time.time(); w,k,un=bnb(bb,0.082625); dt=time.time()-t0
        print(f"m={m:.4f} n={n:.4f} boxes={k} worst={w:.8f} unresolved={un} t={dt:.1f}s", flush=True)
