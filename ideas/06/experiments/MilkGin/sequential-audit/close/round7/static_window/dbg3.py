# -*- coding: utf-8 -*-
import os, sys, json
import numpy as np
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, EXP); sys.path.insert(0, HERE)
import polys, exact_static as es

plans = json.load(open(os.path.join(HERE, "..", "..", "round6", "static_window",
                    "witness_cutplane.json"), encoding="utf-8"))
x = plans["1.8"]["x"]
Pol = [polys.plan_poly(am, x) for am in range(4)]

def acc(r):
    r1,r2,r3=r
    return [1-0.2*(r1+r2+r3), 1-0.2+0.2*(r1-r2-r3),
            1-0.2+0.2*(r2-r1-r3), 1-0.2+0.2*(r3-r1-r2)]

corners = [(1,1,1),(1,0,0),(1,1,0),(0,0,0),(0.5,0.5,0.5),(1,1,1),(0,1,1)]
for r in corners:
    rf=[F(v) for v in r]
    A=acc(r); reg=max(A)-np.array(A)
    # E_vec true
    xi,xj,rk=r; tot=0
    for (i,j,k) in [(0,1,2),(0,2,1),(1,2,0)]:
        xi,xj=r[i],r[j]
        p00=(1-xi)*(1-xj); p01=(1-xi)*xj; p10=xi*(1-xj); p11=xi*xj
        a,b,c,d,e,f,g,y,p,q=x
        A10=a*reg[1+i]+b*reg[1+j]+c*reg[1+k]+d*reg[0]
        A01=a*reg[1+j]+b*reg[1+i]+c*reg[1+k]+d*reg[0]
        A11=e*.5*(reg[1+i]+reg[1+j])+f*reg[1+k]+g*reg[0]
        A00=y*.5*(reg[1+i]+reg[1+j])+p*reg[1+k]+q*reg[0]
        tot+=p10*A10+p01*A01+p11*A11+p00*A00
    Ev=tot/3
    pv=[float(polys.evaluate(Pol[am],rf)) for am in range(4)]
    print(f"r={r} E_vec={Ev/0.2:.4f} Pol/c={[round(z/0.2,4) for z in pv]} acc={[round(z,3) for z in A]}")
