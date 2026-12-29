from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize_scalar
import r12_common as C
def poly_float(poly):
    return lambda x: sum(float(v)*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,v in poly.items())
for hstr in ['6668/10000','66685/100000','6669/10000','6670/10000']:
    h=F(hstr); psi=float(C.psi_of(h)); print('h',hstr)
    best=(-1e9,None,None)
    for k in range(0,41):
        wp=F(k,10000); P=C.polys_f(F(1,3)-wp,wp)
        vals=[]
        for ch in ['J0','J1','J2']:
            f=poly_float(P[ch]); r=minimize_scalar(lambda t: -f((float(h),t,t)), bounds=(0.0,float(h)), method='bounded', options={'xatol':1e-14}); vals.append(-r.fun)
        diff=max(vals)-psi
        if diff>best[0]: best=(diff,k/10000,None)
        if k in [0,5,10,15,20,25,30,35,40]: print(' wp',k/10000,'diff',diff)
    print(' BEST',best)
