"""Independent coefficient audits, Python 3.12 standard library, assertions required."""
from itertools import combinations, product
from math import comb, factorial
from collections import Counter
from functools import lru_cache
from pathlib import Path
import json, sys

def wedges(i): return i*(i-1)//2

def modular(poly, prime, blocks, forbidden, host_degrees):
    """Independent cyclic rotations per vertex block; quotient Boolean transform."""
    r=len(blocks)
    edges=[(i,j) for i,j in combinations(range(r),2) if (i,j) not in forbidden]
    assert len(edges)<=19
    table=[]
    powers=[]
    # Scan edge sets in binary order. A bitset row stores all reachable vertices.
    for mask in range(1<<len(edges)):
        d=[0]*r
        comp=[1<<i for i in range(r)]
        bits=mask
        while bits:
            b=bits&-bits
            i,j=edges[b.bit_length()-1]
            d[i]+=blocks[j]
            d[j]+=blocks[i]
            t=comp[i]|comp[j]
            for h in range(r):
                if (t>>h)&1:comp[h]=t
            bits-=b
        table.append(int(comp[0]==(1<<r)-1))
        powers.append(sum(s*(wedges(v)-wedges(v-c)) for s,v,c in zip(blocks,host_degrees,d)))
    for i in range(len(edges)):
        step=1<<i
        for start in range(step,len(table),step*2):
            for j in range(start,start+step):
                table[j]-=table[j-step]
    pred=[0]*len(poly)
    for c,k in zip(table,powers):pred[k]+=c
    assert all((x-y)%prime==0 for x,y in zip(poly,pred)),('mod',prime,blocks)

def check_mod(poly,n,Q):
    m=1+max(max(e) for e in Q)
    passed=[]
    for p in [2,3,5,7,11,13]:
        # Keep special vertices fixed. Merge ordinary ones into base-p blocks.
        b=[1]*m
        k=n-m
        s=1
        while k:
            b.extend([s]*(k%p))
            k//=p
            s*=p
        if wedges(len(b))-2>19:continue
        deg=[n-1-sum(i in e for e in Q) for i in range(len(b))]
        modular(poly,p,b,Q,deg)
        passed.append(p)
    return passed

def isolate(poly,n,Q):
    """Coefficients at p=1 from one isolated vertex, valid for <n-3 shocks."""
    d=[n-1-sum(i in e for e in Q) for i in range(n)]
    M=len(poly)-1
    counts=[0]*(n-3)
    for i in range(n):
        a=Counter({(0,0):1})
        for j in range(n):
            if j==i or tuple(sorted((i,j))) in Q:continue
            a.update({(c+1,s+d[i]+d[j]-2):v for (c,s),v in list(a.items())})
        for (c,s),v in a.items():
            for k in range(n-3):
                counts[k]+=(-1)**c*v*comb(M-s+wedges(c),k)
    for k,x in enumerate(counts):
        obs=sum(v*comb(M-i,k) for i,v in enumerate(poly) if v)
        assert obs+x==comb(M,k),('isolate',k)

def low(poly,n,Q):
    """Independent weighted Prüfer histogram for trees, first extra edge impossible."""
    L=n-2
    e=L+2*(wedges(n-1)-2)+wedges(L)-1
    gap=n-7
    r=Counter(x for edge in Q for x in edge)
    out=Counter()
    for mask in range(4):
        force=[Q[i] for i in range(2) if (mask>>i)&1]
        deg=Counter(x for edge in force for x in edge)
        comps=[set(x) for x in force]
        if len(comps)==2 and comps[0]&comps[1]:comps=[comps[0]|comps[1]]
        for roots in product(*comps):
            offsets=Counter(roots)
            for i in deg: offsets[i]+=deg[i]-1
            a=Counter({(0,0):1})
            for i in range(n):
                b=Counter()
                for (h,p),w in a.items():
                    for k in range(L-len(force)-h+1):
                        t=k+offsets[i]
                        b[h+k,p+wedges(t)+r[i]*t]+=w*comb(h+k,k)
                a=b
            for (h,p),w in a.items():
                if h==L-len(force):out[e+1+wedges(L)-p]+=(-1)**len(force)*w
    assert all(x==out[i] for i,x in enumerate(poly[:e+gap])), 'tree'
    return e+gap

def top(poly,n,Q):
    """Top three power coefficients via classified complements and clique partitions."""
    @lru_cache(None)
    def clique_parts(adj):
        @lru_cache(None)
        def part(mask):
            if not mask:return {0:1}
            bit=mask&-mask
            nbr=mask&adj[bit.bit_length()-1]
            out=Counter()
            sub=nbr
            while True:
                cur=sub
                while cur:
                    x=cur&-cur
                    if (sub-x)&~adj[x.bit_length()-1]:break
                    cur-=x
                else:
                    for b,w in part(mask-bit-sub).items():out[b+1]+=w
                if not sub:break
                sub=(sub-1)&nbr
            return dict(out)
        return part((1<<n)-1)

    # Non-matching components with exactly 0, 1, or 2 wedges.
    for j,forms in enumerate([[((),1)], [((3,),2)], [((4,),2),((3,3),8)]]):
        result=0
        for lengths,aut in forms:
            core=[]
            start=0
            for length in lengths:
                core.extend((i,i+1) for i in range(start,start+length-1))
                start+=length
            for m in range((n-start)//2+1):
                mult=factorial(n)//(aut*factorial(m)*2**m*factorial(n-start-2*m))
                edges=core+[(i,i+1) for i in range(start,start+2*m,2)]
                mask=[0]*n
                for i,h in edges:
                    mask[i]|=1<<h
                    mask[h]|=1<<i
                def assign(labels,open_set,next_pair,next_single):
                    if len(labels)==len(set(sum(Q,()))):
                        adj=mask.copy()
                        for a,b in Q:
                            x,y=labels[a],labels[b]
                            if adj[x]>>y&1:return 0
                            adj[x]|=1<<y
                            adj[y]|=1<<x
                        return sum((-1)**(b-1)*factorial(b-1)*w for b,w in clique_parts(tuple(adj)).items())
                    value=sum(assign(labels+[i],open_set-{i},next_pair,next_single) for i in open_set)
                    if next_pair<start+2*m:
                        value+=(start+2*m-next_pair)*assign(labels+[next_pair],open_set|{next_pair+1},next_pair+2,next_single)
                    if next_single<n:
                        value+=(n-next_single)*assign(labels+[next_single],open_set,next_pair,next_single+1)
                    return value
                result+=(-1)**(wedges(n)-2-len(edges))*mult*assign([],set(range(start)),start,start+2*m)
                clique_parts.cache_clear()
        sz=len(set(sum(Q,())))
        assert result==poly[-1-j]*(factorial(n)//factorial(n-sz)),('top',j)

def main(path):
    pair=json.loads(Path(path).read_text())
    assert len(pair)==2
    n=next(j for j in (16,17,18) if len(pair[1])==j*wedges(j-1)-4*(j-2)+2)
    for idx,Q in enumerate([[(0,1),(2,3)],[(0,1),(0,2)]]):
        poly=pair[idx]
        assert len(poly)==n*wedges(n-1)-4*(n-2)+1+idx
        assert all(type(x)==int for x in poly)
        print(n,'AB'[idx],'low',low(poly,n,Q),'p=1 end',n-3,flush=True)
        isolate(poly,n,Q)
        top(poly,n,Q)
        print('top 3 powers verified',flush=True)
        print('moduli',check_mod(poly,n,Q),flush=True)
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    main(sys.argv[1])
