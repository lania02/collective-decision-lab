from pathlib import Path
import json,sys
def read(n):
    rows=[]
    for i,line in enumerate(Path(f'p{n}').read_text().splitlines()):
        a,d,w,lo,*data=map(int,line.split())
        assert a==1-i and d==n*(n-1)*(n-2)//2-4*(n-2)+i
        assert len(data)%w==0
        c=[0]*lo
        for j in range(0,len(data),w):
            x=sum(data[j+k]<<(64*k) for k in range(w))
            if x>>(64*w-1):x-=1<<(64*w)
            c.append(x)
        assert len(c)<=d+1 and sum(c)==1
        rows.append(c+[0]*(d+1-len(c)))
    assert len(rows)==2
    return rows
if __name__=='__main__':
    n=int(sys.argv[1])
    pair=read(n)
    if len(sys.argv)>2:
        assert pair==json.loads(Path(sys.argv[2]).read_text())
        print(n,'exact match')
    else:Path(f'pair{n}.json').write_text(json.dumps(pair))
