# -*- coding: utf-8 -*-
"""Float Bernstein B&B probe (degree 3) to gauge box count / achievable ub."""
import heapq, os, sys
from fractions import Fraction as F
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HERE); sys.path.insert(0, os.path.dirname(_HERE))
import seq_poly as sp
from math import comb

D = 4
def poly_to_float(poly):
    T = [[[0.0]*D for _ in range(D)] for _ in range(D)]
    for (i,j,k), v in poly.items():
        T[i][j][k] = float(v)
    return T

def bern(T, a, b):
    wa = [b[0]-a[0], b[1]-a[1], b[2]-a[2]]
    Dc = [[[0.0]*D for _ in range(D)] for _ in range(D)]
    for i in range(D):
        for j in range(D):
            for k in range(D):
                v = T[i][j][k]
                if v == 0: continue
                for p in range(i+1):
                    cp = comb(i,p) * a[0]**(i-p) * wa[0]**p
                    for q in range(j+1):
                        cq = comb(j,q) * a[1]**(j-q) * wa[1]**q
                        for rr in range(k+1):
                            cr = comb(k,rr) * a[2]**(k-rr) * wa[2]**rr
                            Dc[p][q][rr] += v*cp*cq*cr
    def tr(v):
        d0,d1,d2,d3=v
        return d0, d0+d1/3, d0+2*d1/3+d2/3, d0+d1+d2+d3
    B=[[[0.0]*D for _ in range(D)] for _ in range(D)]
    for q in range(D):
        for r in range(D): B[0][q][r],B[1][q][r],B[2][q][r],B[3][q][r]=tr([Dc[0][q][r],Dc[1][q][r],Dc[2][q][r],Dc[3][q][r]])
    B2=[[[0.0]*D for _ in range(D)] for _ in range(D)]
    for p in range(D):
        for r in range(D): B2[p][0][r],B2[p][1][r],B2[p][2][r],B2[p][3][r]=tr([B[p][0][r],B[p][1][r],B[p][2][r],B[p][3][r]])
    B3=[[[0.0]*D for _ in range(D)] for _ in range(D)]
    for p in range(D):
        for q in range(D): B3[p][q][0],B3[p][q][1],B3[p][q][2],B3[p][q][3]=tr([B2[p][q][0],B2[p][q][1],B2[p][q][2],B2[p][q][3]])
    return max(B3[p][q][r] for p in range(D) for q in range(D) for r in range(D))

def feasible(a,b):
    for i in range(3):
        o=[x for x in range(3) if x!=i]
        if b[i]-a[o[0]]-a[o[1]] < -1: return False
    return True

def certify(Ts, target, max_boxes=500000):
    root=((0,0,0),(1,1,1)); ub0=max(bern(T,*root) for T in Ts)
    pq=[(-ub0,0,0,root[0],root[1])]; cnt=1
    while pq:
        ne,dep,_,a,b=heapq.heappop(pq); ub=-ne
        if ub<=target: return True,cnt,dep,ub
        if not feasible(a,b): continue
        w=[b[i]-a[i] for i in range(3)]; ax=max(range(3),key=lambda i:w[i]); mid=(a[ax]+b[ax])/2
        for lo,hi in ((a[ax],mid),(mid,b[ax])):
            aa=list(a);bb=list(b);aa[ax]=lo;bb[ax]=hi; aa=tuple(aa);bb=tuple(bb)
            if not feasible(aa,bb): continue
            u=max(bern(T,aa,bb) for T in Ts); cnt+=1
            heapq.heappush(pq,(-u,dep+1,cnt,aa,bb))
            if cnt>max_boxes: return False,cnt,dep,ub
    return True,cnt,0,None

if __name__=='__main__':
    for m,n in [(1/26,3/5),(1/27,0.598),(0.037,0.598)]:
        polys=[sp.E_poly(a,F(m),F(n)) for a in range(4)]
        Ts=[poly_to_float(p) for p in polys]
        ub0=max(bern(T,(0,0,0),(1,1,1)) for T in Ts)
        for tgt in [0.08273,0.082625]:
            ok,cnt,dep,ubv=certify(Ts,F(tgt))
            print(f"m={m:.4f} n={n:.4f} rootUB={ub0:.5f} target={tgt} ok={ok} boxes={cnt} ub={ubv:.6f}" if ubv else f"m={m:.4f} n={n:.4f} rootUB={ub0:.5f} target={tgt} ok={ok} boxes={cnt}")
