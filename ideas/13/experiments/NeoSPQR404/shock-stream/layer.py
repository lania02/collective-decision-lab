from math import comb
from fractions import Fraction as Q

def loss(n,k):
    m=n-2
    M=n*comb(n-1,2)-4*m+1
    q=Q(k,M-1)
    U=[Q(1),2*m*q]
    for i in range(2,min(2*k,n*n//4)+1):
        U.append(2*m*q*U[-1]+min(m,i-1)*q*U[-2])
    b=sum(comb(n,j)*U[j*(n-j)-2] for j in range(1,n//2+1) if j*(n-j)-2<=2*k)
    return (2*M+1)*b

if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    vals=[(loss(n,n*n//13),n) for n in range(18,48)]
    assert max(vals)[0]<Q(3,4)
    print('largest scaled bound',max(vals)[1],float(max(vals)[0]))
    n=48
    a=n*Q(3,5)**(n//2)
    assert a<Q(1,1000)
    assert n**3*(n*Q(3,5)**(n-3)+Q(25,9)*a*a*Q(1000,999))<1
