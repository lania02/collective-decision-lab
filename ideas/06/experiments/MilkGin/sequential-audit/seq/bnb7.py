# -*- coding: utf-8 -*-
"""Float v7: closed-form interval arithmetic, per-b E_b=acc_b-A_policy upper bound (probe)."""
import itertools, time
C = 0.2

def iv(a, b): return (a, b)
def iadd(x, y): return (x[0]+y[0], x[1]+y[1])
def isub(x, y): return (x[0]-y[1], x[1]-y[0])
def imul(x, y):
    p = [x[0]*y[0], x[0]*y[1], x[1]*y[0], x[1]*y[1]]
    return (min(p), max(p))
def ival(v): return (v, v)

def make_policy(m, n):
    def acc_i(r, i):
        others = [k for k in range(3) if k != i]
        return isub(ival(1-C), imul(ival(C), isub(r[i], iadd(r[others[0]], r[others[1]]))))
    def acc_maj(r):
        return isub(ival(1), imul(ival(C), iadd(iadd(r[0], r[1]), r[2])))
    def A_policy(r):
        acc = [acc_maj(r)] + [acc_i(r, i) for i in range(3)]
        out = ival(0.0)
        for i in range(3):
            others = [k for k in range(3) if k != i]; j, l = others
            a = imul(ival(m), acc[0])
            b = imul(ival((1-m)/2), acc[j+1])
            c = imul(ival((1-m)/2), acc[l+1])
            A_L2 = iadd(iadd(a, b), c)
            e1 = imul(r[i], iadd(imul(r[i], acc[i+1]), imul(isub(ival(1), r[i]), A_L2)))
            A_L4_j = iadd(imul(ival(n), acc[0]), imul(ival(1-n), acc[l+1]))
            A_L4_l = iadd(imul(ival(n), acc[0]), imul(ival(1-n), acc[j+1]))
            e2 = imul(imul(ival(1), isub(ival(1), r[i])), ival(0.5))
            e2 = imul(e2, iadd(iadd(imul(r[j], acc[j+1]), imul(isub(ival(1), r[j]), A_L4_j)),
                               iadd(imul(r[l], acc[l+1]), imul(isub(ival(1), r[l]), A_L4_l))))
            out = iadd(out, iadd(e1, e2))
        return imul(out, ival(1/3))
    def box_bound(L, U):
        r = [(L[k], U[k]) for k in range(3)]
        A = A_policy(r)
        acc = [acc_maj(r)] + [acc_i(r, i) for i in range(3)]
        best = -1e9
        for b in range(4):
            eb = isub(acc[b], A)
            best = max(best, eb[1])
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
    for m,n in [(0.037,0.598),(1/26,0.598)]:
        bb=make_policy(m,n)
        t0=time.time(); w,k,un=bnb(bb,0.082625); dt=time.time()-t0
        print(f"m={m:.4f} n={n:.4f} boxes={k} worst={w:.8f} unresolved={un} t={dt:.1f}s", flush=True)
