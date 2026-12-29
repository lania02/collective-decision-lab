from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize_scalar
import r12_common as C
def poly_float(poly):
    return lambda x: sum(float(v)*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,v in poly.items())
for hstr in ['6667/10000','6668/10000','6669/10000','66695/100000']:
    h=F(hstr); psi=float(C.psi_of(h)); print('h',hstr,'psi',psi)
    best=(-1,None,None)
    for wp in [F(0)]+[F(k,1000000) for k in [1,2,5,10,20,30,50,70,100,150,200,300,500,700,1000]]:
        P=C.polys_f(F(1,3)-wp,wp)
        vals=[]
        for ch in ['J0','J1','J2']:
            f=poly_float(P[ch]); r=minimize_scalar(lambda t: -f((float(h),t,t)), bounds=(0.0,float(h)), method='bounded', options={'xatol':1e-14}); vals.append((-r.fun,ch,r.x))
        val,ch,t=max(vals)
        if val-psi>best[0]: best=(val-psi,float(wp),ch)
        print(' wp',float(wp),'diff',val-psi,'ch',ch)
    print(' BEST',best)
