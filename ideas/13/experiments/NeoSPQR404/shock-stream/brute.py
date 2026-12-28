"""Direct n=5 regression. Enumerate every shock set, without partitions."""
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import json,sys

def brute(Q):
    edges=[e for e in combinations(range(5),2) if e not in Q]
    hits=[(1<<i)|(1<<j) for i,j in combinations(range(8),2)
          if set(edges[i])&set(edges[j])]
    good=set()
    for fallen in range(1<<8):
        cc={0}
        for _ in range(4):
            for i,(a,b) in enumerate(edges):
                if not fallen>>i&1 and (a in cc or b in cc):
                    cc.update((a,b))
        if len(cc)==5:good.add(fallen)
    result=Counter()
    def go(i,fallen,k):
        if i==len(hits):
            if fallen in good:result[k]+=1
            return
        go(i+1,fallen,k)
        go(i+1,fallen|hits[i],k+1)
    go(0,0,0)
    return len(hits),result

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    a,b=json.loads(Path(sys.argv[1]).read_text())
    for c,e in [(a,(2,3)),(b,(0,2))]:
        m,t=brute([(0,1),e])
        assert len(c)==m+1
        for k in range(m+1):
            assert sum(v*comb(m-j,k) for j,v in enumerate(c))==t[k]
        print(m,2**m,sum(t.values()))
