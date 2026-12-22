"""Physical shock-layer cross-check using ordinary coefficients."""
from pathlib import Path
from math import comb
import json
def rows(c,N):
    z=[0]*(N+1)
    for i,v in enumerate(c):
        if not v:continue
        for k in range(N-i+1):
            z[k]+=v
            v=v*(N-i-k)//(k+1)
    return z
def signs(z):
    starts=[]
    last=0
    for i,v in enumerate(z):
        s=(v>0)-(v<0)
        if s and s!=last:
            starts.append((i,s));last=s
    return starts

def transform(c):
    # A second conversion, counting successes instead of fired slots.
    t=[c[0]]
    for v in c[1:]:
        t=[t[0]]+[x+y for x,y in zip(t,t[1:])]+[t[-1]+v]
    return t

def score(c,p,d):
    # Sum c_k ((1-p)/p)^k and its first moment with common denominator.
    f=g=0
    power=1
    for i in range(len(c)-1,-1,-1):
        f=f*(d-p)+power*c[i]
        g=g*(d-p)+power*c[i]*i
        power*=p
    assert f>0
    return g,f

def certify(path):
    assert __debug__
    a,b=json.loads(Path(path).read_text())
    M=len(a)
    n=next(n for n in range(9,19) if n*comb(n-1,2)-4*(n-2)+1==M)
    assert len(b)==M+1 and sum(a)==sum(b)==1
    y,x=rows(a,M-1),rows(b,M)
    Y=[v+w for v,w in zip(y+[0],[0]+y)]
    for f in (x,Y):
        assert all(0<=v<=comb(M,i) for i,v in enumerate(f))
    e=n-2+2*(comb(n-1,2)-2)+comb(n-2,2)-1
    u=M-e
    assert all(v>0 for v in y[:u]+x[:u]) and not any(x[u:]+y[u:])
    delta=[Y[k]-x[k] for k in range(M+1)]
    assert delta[u]==8 and sum(delta)<0
    ds=signs(delta)
    assert [i for k,i in ds]==[1,-1,1]
    print(n,'M,e,u',M,e,u,'A-B by fired count',ds)
    print('by success count',signs(delta[::-1]))
    assert all(x[k+1]*y[k]>x[k]*y[k+1] for k in range(u-1))
    gain=[x[k+1]*Y[k]-x[k]*Y[k+1] for k in range(u)]
    gs=signs(gain)
    print('adjusted minors',gs,'physical probability B-A',signs([(M-k)*x[k]-M*y[k] for k in range(M)]))
    assert [s for k,s in gs]==[-1,1,-1]
    assert all(gain[k]>0 for k in range(gs[1][0],gs[2][0]))
    # Exact dyadic bracketing by ordinary powers.
    D=[v-w for v,w in zip(a+[0],b)]
    W=[0]*(2*M-1)
    for i,v in enumerate(a):
        if not v:continue
        for j,w in enumerate(b):
            if w and j!=i:W[i+j-1]+=(j-i)*v*w
    assert transform(D)==delta[::-1]
    ws=signs(transform(W))
    assert [s for k,s in ws]==[1,-1,1]
    print('derivative numerator',ws)
    if n==18:
        assert all(t<0 for t in delta[::-1][2040:2078])
        assert all(t>0 for t in delta[::-1][2078:2316])
    d=1<<50
    def sign(c,p):
        f=0
        for i,v in enumerate(reversed(c)):
            f=f*p+(v<<(50*i))
        return (f>0)-(f<0)
    def bracket(c,lo,hi,left):
        # For endpoints 0 and 1 the one-sided sign comes from the proof.
        while hi-lo>1:
            t=(lo+hi)//2
            if sign(c,t)==left:lo=t
            else:hi=t
        assert sign(c,lo)==left and sign(c,hi)==-left
        print('bracket',lo,hi,'/',d,lo/d,hi/d,flush=True)
        return lo,hi
    print('roots in p')
    bracket(D,0,d//2,1)
    l,r=bracket(D,d//2,d,-1)
    print('stationary B/A in p')
    assert sign(W,3*d//4)<0
    _,i=bracket(W,0,3*d//4,1)
    j,_=bracket(W,3*d//4,d,-1)
    assert i<l<r<j
    # Bound J_B-J_A-q using monotonicity of each physical mean.
    def margin(pb,pa,scale):
        g,f=score(x,pb,d)
        h,z=score(y,pa,d)
        return scale*((g*z-h*f)*d-(d-pa)*f*z)//(f*z*d)
    scale=10**9
    low,high=margin(r,l,scale),margin(l,r,scale)+1
    assert 0<low<high
    print('J_B-J_A-q times',scale,'in',low,high)
if __name__=='__main__':
    import sys
    if not __debug__:raise SystemExit('assertions required')
    certify(sys.argv[1])
